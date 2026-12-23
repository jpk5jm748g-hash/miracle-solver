#!/usr/bin/env python3
"""Pure Pauli counting lower bound, exact erasure recovery and geometry frames.
All rank and recovery coefficient arithmetic integer/rational. Greedy search
is deterministic with fixed seeds; every accepted result checked independently.
"""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction as Q
from math import comb,ceil
import csv,json, numpy as np, sympy as sp, sys
D=Path(__file__).resolve().parents[1]/'data';N=51;M=209
s,r=divmod(M,18); S=N*(r*comb(s+1,2)+(18-r)*comb(s,2)); P=comb(M,2)
C=max(k*S-P*k*(k+1)//2 for k in range(N)); repeats=ceil(Q(2*C,M-143)); slack=M*(N+comb(N,2))-(12*N+216*comb(N,2)); assert (C,repeats,slack)==(48114,1458,1122)
# Reconstruct exact local frame (do not trust previous certificate).
basis=np.loadtxt(D/'r8_pure_basis_15.csv',delimiter=',',skiprows=1,dtype=int)[:,1:]; coords=list(product(range(4),repeat=2))[1:]; f=[]
for p,q,s in basis:
 R=[1]+[int(s)*(p==i) for i in range(1,4)]; W=[-int(s)*(p==q)]+[int(q==i) for i in range(1,4)];f.append([int(W[a]*R[b]) for a,b in coords])
F=sp.Matrix(f); K0=2*F.inv();assert all(v.q==1 for v in K0);K=np.array(K0.tolist(),dtype=np.int64);assert np.array_equal(K@np.asarray(f),2*np.eye(15,dtype=int));assert np.abs(K).sum(1).max()==4
A=np.loadtxt(D/'r8_pure_frame_495.csv',delimiter=',',skiprows=1,dtype=int); edges=np.array(list(combinations(range(N),2))); c=15*A[:,edges[:,0]]+A[:,edges[:,1]]; E=len(edges); ee=np.arange(E)
# Each missing grid entry must contribute to exactly one trace-trace equation,
# with coefficient +1 or -1 in the integer-scaled recovery matrix.
R=np.kron(K,K); tr=[15*i+j for i,j in product(range(3),repeat=2)]; W=R[tr];group=np.full(225,-1,int)
for j in range(225):
 ix=np.flatnonzero(W[:,j]);assert len(ix)<=1
 if len(ix):assert abs(W[ix[0],j])==1;group[j]=ix[0]
best=None; bestseed=None
for seed in range(100):
 rng=np.random.default_rng(seed);cnt=np.zeros((E,225),np.int16);np.add.at(cnt,(np.broadcast_to(ee,c.shape),c),1);seen=np.zeros((E,9),bool);keep=np.ones(len(A),bool)
 for m in rng.permutation(len(A)):
  uniq=cnt[ee,c[m]]==1; ids=ee[uniq]; groups=group[c[m,uniq]]
  if (groups<0).any() or seen[ids,groups].any(): continue
  keep[m]=False;cnt[ee,c[m]]-=1;seen[ids,groups]=True
 if best is None or keep.sum()<best.sum():best=keep.copy();bestseed=seed;print('new best',seed,keep.sum(),flush=True)
B=A[best]; assert all(len(set(B[:,i]))==15 for i in range(N))
# Independent exact verification: form actual reconstruction weights from missing pattern.
# R maps all entries to 4*B_ij. Trace rows W give nine exact equations.
def check_frame(arr,edges):
  cache={};hist={};maxnorm=0;cells=0;maxmissing=0
  for i,j in edges:
   obs=np.unique(15*arr[:,i]+arr[:,j]);missing=tuple(sorted(set(range(225))-set(obs))); cells+=len(obs);maxmissing=max(maxmissing,len(missing));hist[len(missing)]=hist.get(len(missing),0)+1
   if missing not in cache:
    w=R.copy(); groups=[]
    for m in missing:
     ix=np.flatnonzero(W[:,m]);assert len(ix)==1; k=int(ix[0]);assert k not in groups;groups.append(k);assert abs(W[k,m])==1
     w-=np.outer(w[:,m],W[k]*W[k,m]);assert np.all(w[:,m]==0)
    assert not w[tr].any() if len(missing)==9 else True # trace rows vanish on the physical constrained grid, not necessarily arbitrary observations
    # verify composition exactly on the physical 216-coordinate subspace
    FF=np.kron(np.asarray(f,dtype=np.int64),np.asarray(f,dtype=np.int64)); free=np.setdiff1d(np.arange(225),tr)
    assert np.array_equal(w@FF[:,free],4*np.eye(225,dtype=int)[:,free])
    cache[missing]=int(np.abs(w[free]).sum(1).max())
   maxnorm=max(maxnorm,cache[missing])
  return {'edges':len(edges),'observed_cells':cells,'max_missing_per_pair':maxmissing,'missing_histogram':hist,'max_pair_amplification':str(Q(maxnorm,4)),'distinct_erasure_patterns':len(cache)}
rec=check_frame(B,edges);print('pure checks',len(B),rec,flush=True)
header=','.join(f'site{i+1}' for i in range(N));np.savetxt(D/'r10_pure_frame.csv',B,fmt='%d',delimiter=',',header=header,comments='')
# 4-color graph: OA from x,y,x+y,x+2y mod15; all 2x2 determinants units.
OA=np.array([[x,y,(x+y)%15,(x+2*y)%15] for x,y in product(range(15),repeat=2)])
assert all(len(np.unique(15*OA[:,i]+OA[:,j]))==225 for i,j in combinations(range(4),2))
# On a bipartite graph, omit exactly one grid cell per trace group (9), retain all local labels.
remove=[next(j for j in range(225) if group[j]==g) for g in range(9)]; keep2=[j for j in range(225) if j not in remove]; assert len(keep2)==216
rec2=check_frame(OA[keep2,:2],[(0,1)]); assert len(set(OA[keep2,0]))==len(set(OA[keep2,1]))==15
# Four-color simultaneous nine-cell erasures (explicit exact-cover certificate).
erase4=[32,73,43,2,4,0,30,60,62]; assert len(set(erase4))==9
OA216=np.delete(OA,erase4,axis=0); assert OA216.shape==(216,4)
cert4=check_frame(OA216,list(combinations(range(4),2))); assert cert4["max_missing_per_pair"]==9
assert all(len(set(OA216[:,i]))==15 for i in range(4))
np.savetxt(D/"r10_color_frame_216.csv",OA216,fmt="%d",delimiter=",",header="color0,color1,color2,color3",comments="")
# Explicit graphs from R6.
vs=list(product(range(3),repeat=3)); vi={v:i for i,v in enumerate(vs)}
e1=sorted({tuple(sorted((vi[v],vi[tuple((x+1)%3 if j==d else x for j,x in enumerate(v))]))) for v in vs for d in range(3)}); co1=[sum(v)%3 for v in vs]
e2=[(2*x,2*x+1) for x in range(5)]+[(2*x+y,2*(x+1)+y) for x in range(4) for y in range(2)]+[(8,1),(9,0)]
# greedy 4-color by maximum degree 3, verify
co2=[]
for i in range(10):
 used={co2[j] for a,b in e2 for j in ([b] if a==i else [a] if b==i else []) if j<i}; co2.append(next(c for c in range(4) if c not in used))
e3=[(9*x+3*y+z,9*((x+1)%5)+3*y+z) for x in range(5) for y in range(3) for z in range(3)]; e3 += [(9*x+3*y+z,9*x+3*(y+1)+z) for x in range(5) for y in range(2) for z in range(3)];e3 += [(9*x+3*y+z,9*x+3*y+z+1) for x in range(5) for y in range(3) for z in range(2)]; co3=[([0,1,0,1,2][x]+y+z)%3 for x,y,z in product(range(5),range(3),range(3))]
geo={}
for name,co,es in [('T3',co1,e1),('Mobius',co2,e2),('SolidTorus',co3,e3)]:
 assert all(co[i]!=co[j] for i,j in es); arr=OA216[:,co];recg=check_frame(arr,es); assert Q(recg['max_pair_amplification'])<=6
 np.savetxt(D/f'r10_{name}_216.csv',arr,fmt='%d',delimiter=',',header=','.join(f'site{i+1}' for i in range(len(co))),comments='')
 geo[name]={'sites':len(co),'colors':max(co)+1,'edges':len(es),'settings':216,'pair_amplification':recg['max_pair_amplification'],'dimension_lower':ceil(Q(12*len(co)+216*len(es),len(co)+len(es))),'coloring':co}
result={'lower_bound':210,'M209_row_agreements':S,'pair_of_settings_count':P,'edge_collision_lower':C,'duplicate_rows_lower':repeats,'rank_slack':slack,'pure_settings':len(B),'greedy_seed':bestseed,'pure_certificate':rec,'bipartite_settings':216,'bipartite_certificate':rec2,'four_color_settings':216,'four_color_certificate':cert4,'four_color_removed_rows_zero_based':erase4,'geometry':geo,'python':sys.version,'numpy':np.__version__}
(D/'r10_pure_certificate.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2),flush=True)
