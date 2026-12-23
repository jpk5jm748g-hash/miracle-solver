#!/usr/bin/env python3
"""GF16 x Z15 shared diagonal construction, exact erasure validation."""
from pathlib import Path
from itertools import combinations,product
from fractions import Fraction
import numpy as np,sympy as sp,json,hashlib,sys
D=Path(__file__).resolve().parents[1]/'data'
N=51; edges=np.array(list(combinations(range(N),2))); E=len(edges); ee=np.arange(E)
coords=list(product(range(4),repeat=2))[1:]
basis=np.loadtxt(D/'r8_pure_basis_15.csv',delimiter=',',skiprows=1,dtype=int)[:,1:]
def feat(p,q,s):
 r=[1]+[int(s)*(p==i) for i in range(1,4)]; w=[-int(s)*(p==q)]+[int(q==i) for i in range(1,4)]
 return [int(w[a]*r[b]) for a,b in coords]
F=np.array([feat(*b) for b in basis],dtype=np.int64);K0=2*sp.Matrix(F).inv();assert all(v.q==1 for v in K0);K=np.array(K0.tolist(),dtype=np.int64);assert np.array_equal(K@F,2*np.eye(15,dtype=int))
R=np.kron(K,K); tr=[15*i+j for i,j in product(range(3),repeat=2)];W=R[tr];group=np.full(225,-1,int)
for j in range(225):
 ix=np.flatnonzero(W[:,j]); assert len(ix)<=1
 if len(ix): assert abs(W[ix[0],j])==1;group[j]=ix[0]
def mul(a,b):
 v=0
 while b:
  if b&1:v^=a
  b>>=1;a<<=1
  if a&16:a^=19
 return v
# first block has 17 distinct slopes; projective infinity is x.
A=np.array([[min(mul(s,x)^y if s<16 else x,14) for s in range(17)] for x,y in product(range(16),repeat=2)],dtype=np.int64)
assert all(len(set(15*A[:,i]+A[:,j]))==225 for i,j in combinations(range(17),2))
A=np.tile(A,(1,3))
# Three columns whose off-diagonal pairs are bijections of off-diagonal cells.
B=np.array([[x,y,(2*x-y)%15] for x,y in product(range(15),repeat=2) if x!=y],dtype=np.int64)
assert all(set(15*B[:,i]+B[:,j])=={15*x+y for x,y in product(range(15),repeat=2) if x!=y} for i,j in combinations(range(3),2))
B=np.repeat(B,17,axis=1)
C=np.unique(np.vstack((A,B)),axis=0); c=15*C[:,edges[:,0]]+C[:,edges[:,1]]
cnt0=np.zeros((E,225),np.int16);np.add.at(cnt0,(np.broadcast_to(ee,c.shape),c),1);assert cnt0.min()>0
print('base',len(C),flush=True)
# Greedy deletion: keep exact pair rank and optional cap on exact inverse amplification.
# Cache complete inverse rows for each possible subset of one missing entry per group.
free=np.setdiff1d(np.arange(225),tr); FF=np.kron(F,F)[:,free]
cache={}
def inverse(missing):
 if missing in cache:return cache[missing]
 w=R.copy()
 for m in missing:
  g=group[m];assert g>=0;w-=np.outer(w[:,m],W[g]*W[g,m]);assert not w[:,m].any()
 assert not w[:,list(missing)].any();assert np.array_equal(w@FF,4*np.eye(225,dtype=np.int64)[:,free])
 result=int(np.abs(w[free]).sum(1).max());cache[missing]=result;return result
best=None;seedbest=None
for seed in range(64):
 cnt=cnt0.copy();seen=np.zeros((E,9),bool);keep=np.ones(len(C),bool)
 for m in np.random.default_rng(seed).permutation(len(C)):
  uniq=cnt[ee,c[m]]==1; ids=ee[uniq]; gs=group[c[m,uniq]]
  if (gs<0).any() or seen[ids,gs].any():continue
  keep[m]=False;cnt[ee,c[m]]-=1;seen[ids,gs]=True
 if best is None or keep.sum()<best.sum():best=keep.copy();seedbest=seed;print('best',seed,int(keep.sum()),flush=True)
Z=C[best];assert all(len(set(Z[:,i]))==15 for i in range(N))
hist={};mx=0;cells=0
for i,j in edges:
 obs=np.unique(15*Z[:,i]+Z[:,j]);missing=tuple(sorted(set(range(225))-set(obs)));gs=group[list(missing)];assert (gs>=0).all() and len(set(gs))==len(gs)
 mx=max(mx,inverse(missing));hist[len(missing)]=hist.get(len(missing),0)+1;cells+=len(obs)
header=','.join(f'site{i+1}' for i in range(N))
np.savetxt(D/'r11_pure_frame.csv',Z,fmt='%d',delimiter=',',header=header,comments='')
# Also preserve the no-erasure baseline, which inherits pair inverse norm <=4.
np.savetxt(D/'r11_full_grid_frame.csv',C,fmt='%d',delimiter=',',header=header,comments='')
res=dict(sites=N,edges=E,full_grid_settings=len(C),compact_settings=len(Z),seed=seedbest,distinct_erasure_patterns=len(cache),observed_pair_cells=cells,max_pair_amplification=str(Fraction(mx,4)),missing_histogram=hist,full_grid_pair_amplification=4,numpy=np.__version__,python=sys.version)
(D/'r11_construct_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2),flush=True)
