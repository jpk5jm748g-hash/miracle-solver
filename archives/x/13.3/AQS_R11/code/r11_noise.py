#!/usr/bin/env python3
"""Exact pair-score minimax duals, 18-setting local frame, and shared full-grid witness."""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction as Q
import numpy as np, sympy as sp,json,sys,hashlib
D=Path(__file__).resolve().parents[1]/'data';co=list(product(range(4),repeat=2))[1:];N=51;edges=list(combinations(range(N),2));tr=[15*i+j for i,j in product(range(3),repeat=2)];free=np.setdiff1d(np.arange(225),tr)
def feat(p,q,s):
 r=[1]+[int(s)*(p==i) for i in range(1,4)];w=[-int(s)*(p==q)]+[int(q==i) for i in range(1,4)]
 return [w[a]*r[b] for a,b in co]
b15=np.loadtxt(D/'r8_pure_basis_15.csv',delimiter=',',skiprows=1,dtype=int)[:,1:];F=np.array([feat(*b) for b in b15]);K=np.array((2*sp.Matrix(F).inv()).tolist(),dtype=np.int64);R=np.kron(K,K);W=R[tr];FF=np.kron(F,F)[:,free];I4=4*np.eye(225,dtype=np.int64)[:,free]
# Exact dual LP with disjoint trace-constraint supports. On each nonerased
# support group choose a median (all W entries have modulus one).
def min_dual(missing):
 A=R.copy();missing=set(missing)
 for g in range(9):
  ids=np.flatnonzero(W[g]); assert np.all(np.abs(W[g,ids])==1)
  ms=sorted(missing.intersection(ids));assert len(ms)<=1
  if ms: delta=A[:,ms[0]]*W[g,ms[0]]
  else: delta=np.sort(A[:,ids]*W[g,ids],axis=1)[:,len(ids)//2]
  A-=np.outer(delta,W[g])
 assert not A[:,sorted(missing)].any();assert np.array_equal(A@FF,I4)
 return np.abs(A[free]).sum(axis=1),A[free]
# Minimax radius: each coefficient is half the width of its difference set,
# dual optimum is min l1 weight; analytic primal witness via signs and one
# independent balancing constraint per trace group.
def witness(row,missing):
 v=np.sign(row).astype(np.int64);obs=np.ones(225,dtype=bool);obs[list(missing)]=False
 for g in range(9):
  ids=np.flatnonzero(W[g]);ms=[m for m in ids if not obs[m]]
  if ms:
   m=ms[0];v[m]=0;v[m]=-int(W[g]@v)*int(W[g,m])
  else:
   rem=-int(W[g]@v)
   for i in ids:
    if row[i]==0 and rem:
     x=1 if rem>0 else -1;v[i]=x*W[g,i];rem-=x
   assert rem==0
 assert not (W@v).any() and np.abs(v[obs]).max()<=1
 assert int(row@v)==int(np.abs(row).sum())
 return v
res={}
for name,file in [('R8_495','r8_pure_frame_495.csv'),('R10_477','r10_pure_frame.csv'),('R11_465','r11_full_grid_frame.csv'),('R11_453','r11_pure_frame.csv')]:
 A=np.loadtxt(D/file,delimiter=',',skiprows=1,dtype=int);cache={};maxamp=0;hist={};nwit=0
 for i,j in edges:
  missing=tuple(sorted(set(range(225))-set(15*A[:,i]+A[:,j])))
  if missing not in cache:
   norms,dual=min_dual(missing)
   # Every coordinate gets matching primal and dual witness.
   for k,row in enumerate(dual):
    v=witness(row,missing);assert int(R[free[k]]@v)==int(norms[k]);nwit+=1
   cache[missing]=int(norms.max())
  maxamp=max(maxamp,cache[missing]);hist[str(Q(cache[missing],4))]=hist.get(str(Q(cache[missing],4)),0)+1
 res[name]={'settings':len(A),'patterns':len(cache),'verified_coordinate_primal_dual_pairs':nwit,'exact_max_pair_only_amplification':str(Q(maxamp,4)),'edge_amplification_histogram':hist}
 print(name,res[name],flush=True)
# Full 18-symbol local frame. Explicit integral twice-dual.
b18=list(product(range(1,4),range(1,4),(-1,1)));F18=np.array([feat(*b) for b in b18],dtype=np.int64);D2=np.zeros((15,18),dtype=np.int64)
for i,(a,b) in enumerate(co):
 q=a or b; other=next(p for p in range(1,4) if p!=q)
 def add(p,s,k):D2[i,b18.index((p,q,s))]+=k
 if a==0:
  for s in [-1,1]:add(other,s,1);add(q,s,-1)
 elif b==0:
  for s in [-1,1]:add(other,s,1)
 else:
  for s in [-1,1]:add(b,s,s)
assert np.array_equal(D2@F18,2*np.eye(15,dtype=np.int64));norms=np.abs(D2).sum(axis=1);assert np.array_equal(norms,np.array([4]*3+[2]*12))
Dpair=np.kron(D2,D2)[free];Fpair=np.kron(F18,F18)[:,free];assert np.array_equal(Dpair@Fpair,4*np.eye(216,dtype=np.int64))
# Explicit rational primal witnesses for all 216 pair coefficients.
local=[]
for i,(a,b) in enumerate(co):
 x=np.zeros(15,dtype=np.int64);x[i]=1 if a else 2
 if a==0:x[co.index((b,0))]=1
 assert np.max(np.abs(F18@x))==1;local.append(x)
amp=np.abs(Dpair).sum(axis=1)//4
for k,l in enumerate(free):
 i,j=divmod(int(l),15);x=np.kron(local[i],local[j]);assert not x[tr].any();assert np.abs(np.kron(F18,F18)@x).max()<=1;assert x[l]==amp[k]
assert (amp==1).sum()==144 and (amp==2).sum()==72
# 18 symbols: 17 slopes in GF(19), three groups; second block Z18 OA.
A=np.array([[min((s*x+y)%19,17) for s in range(17)] for x,y in product(range(19),repeat=2)],dtype=np.int64);A=np.tile(A,(1,3));B=np.repeat(np.array([[x,y,(x+y)%18] for x,y in product(range(18),repeat=2) if x or y],dtype=np.int64),17,axis=1);Z=np.unique(np.vstack((A,B)),axis=0)
assert all(len(np.unique(18*Z[:,i]+Z[:,j]))==324 for i,j in edges)
assert all(len(set(Z[:,i]))==18 for i in range(51))
np.savetxt(D/'r11_robust_frame_18.csv',Z,fmt='%d',delimiter=',',header=','.join(f'site{i+1}' for i in range(51)),comments='');np.savetxt(D/'r11_basis_18.csv',np.column_stack((np.arange(18),b18)),fmt='%d',delimiter=',',header='index_0based,prep_axis,readout_axis,prep_sign',comments='');np.savetxt(D/'r11_dual18_twice.csv',D2,fmt='%d',delimiter=',')
# Spectator trace component for a single row is one signed basis vector;
# use its dual directly, avoiding multiplication of coefficient norm by f norm.
# 12 singleton entries <= (1+2d)e, 144 pair entries <= e and 72 <= 2e.
res['R11_full18']={'settings':len(Z),'pair_grid_cells_verified':len(edges)*324,'exact_max_pair_only_amplification':2,'nontrace_nontrace_coordinate_count':144,'mixed_trace_coordinate_count':72,'primal_dual_coordinate_checks':216,'singleton_amplification_at_degree50':101,'incident_diamond_amplification_at_degree50':12+312*50,'note':'exact optimum in independent pair-tangent model with adversarial equal score error, not joint estimator or stochastic resource optimum'}
res['environment']={'python':sys.version,'numpy':np.__version__,'sympy':sp.__version__}
(D/'r11_noise_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2),flush=True)
