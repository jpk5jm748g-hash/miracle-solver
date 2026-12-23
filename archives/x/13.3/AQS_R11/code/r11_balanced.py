#!/usr/bin/env python3
"""Balanced k-wise pure setting arrays and exact spectator cancellation."""
from pathlib import Path
from itertools import product,combinations
import numpy as np,json,sys
D=Path(__file__).resolve().parents[1]/'data'; b18=np.loadtxt(D/'r11_basis_18.csv',delimiter=',',skiprows=1,dtype=int)[:,1:];co=list(product(range(4),repeat=2))[1:]; F=[];G=[]
for p,q,s in b18:
 r=[1]+[int(s)*(p==i) for i in range(1,4)];w=[-int(s)*(p==q)]+[int(q==i) for i in range(1,4)];F.append([w[a]*r[b] for a,b in co]);G.append([r[b] if a==0 else 0 for a,b in co])
F=np.array(F,dtype=np.int64);G=np.array(G,dtype=np.int64);D2=np.loadtxt(D/'r11_dual18_twice.csv',delimiter=',',dtype=np.int64);assert np.array_equal(D2@F,2*np.eye(15,dtype=np.int64))
def field(q,poly):
 def mul(a,b):
  v=0
  while b:
   if b&1:v^=a
   b>>=1;a<<=1
   if a&q:a^=poly
  return v
 tab=np.array([[mul(a,b) for b in range(q)] for a in range(q)],dtype=np.int64)
 assert all(len(set(tab[a]))==q for a in range(1,q));assert np.array_equal(tab,tab.T)
 # distributivity, associativity, identity checked independently
 for a in range(q):
  assert np.array_equal(tab[a,np.bitwise_xor.outer(np.arange(q),np.arange(q))],np.bitwise_xor.outer(tab[a],tab[a]))
  assert np.array_equal(tab[tab[a,:,None],np.arange(q)[None,:]],tab[a,tab])
 assert np.array_equal(tab[1],np.arange(q))
 return tab
def make(q,poly,n,k):
 tab=field(q,poly); c=np.array(list(product(range(q),repeat=k)),dtype=np.int64); A=np.zeros((len(c),n),dtype=np.int64)
 for i in range(n):
  p=c[:,-1].copy()
  for j in range(k-2,-1,-1):p=tab[p,i]^c[:,j]
  A[:,i]=2*((p//2)%9)+(p%2)
 mult=np.bincount(2*((np.arange(q)//2)%9)+(np.arange(q)%2),minlength=18);assert (mult>0).all() and np.array_equal(mult[::2],mult[1::2]);assert not (mult@G).any()
 checks=0
 for s in range(1,k+1):
  expected=mult.copy()
  for j in range(s-1):expected=np.kron(expected,mult)
  expected=expected*q**(k-s)
  for T in combinations(range(n),s):
   ids=np.ravel_multi_index(A[:,T].T,(18,)*s);assert np.array_equal(np.bincount(ids,minlength=18**s),expected);checks+=18**s
 return A,mult,checks
A,m,checks=make(64,0x43,51,2)
np.savetxt(D/'r11_balanced_frame_51.csv',A,fmt='%d',delimiter=',',header=','.join(f'site{i+1}' for i in range(51)),comments='')
print('51 site balanced rows',len(A),'exact marginal cells',checks,flush=True)
# All 14 nonempty supports of size <=3 of a four-site synthetic dictionary.
B,m3,checks3=make(32,0x25,4,3); rng=np.random.default_rng(211);supports=[s for k in (1,2,3) for s in combinations(range(4),k)]; tensors={}
for S in supports:
 x=rng.integers(-2,3,size=(15,)*len(S),dtype=np.int64);x[(slice(0,3),)*len(S)]=0;tensors[S]=x
verified=0
for S in supports:
 s=len(S); y=np.zeros(len(B),dtype=np.int64)
 for T,x in tensors.items():
  if not set(S).issubset(T):continue
  k=len(T); mat=[F if i in S else G for i in T]; letters='abc'[:k]; upper='ABC'[:k]; sig=letters+','+','.join(upper[i]+letters[i] for i in range(k))+'->'+upper
  grid=np.einsum(sig,x,*mat,optimize=True); y+=grid[tuple(B[:,i] for i in T)]
 sig='abc'[:s]+','+','.join('ABC'[i]+'abc'[i] for i in range(s))+'->'+'ABC'[:s]
 expected=np.einsum(sig,tensors[S],*[F]*s,optimize=True)
 ids=np.ravel_multi_index(B[:,S].T,(18,)*s);counts=np.bincount(ids,minlength=18**s)
 sums=np.zeros(18**s,dtype=np.int64);np.add.at(sums,ids,y);assert np.array_equal(sums,expected.ravel()*counts)
 # Recover centered PTM tensor exactly by multiplying by integer twice-duals.
 sig='ABC'[:s]+','+','.join('abc'[i]+'ABC'[i] for i in range(s))+'->'+'abc'[:s]
 rec=np.einsum(sig,expected,*[D2]*s,optimize=True);assert np.array_equal(rec,2**s*tensors[S]);verified+=15**s-3**s
print('4 site 3-local exact coordinate recovery',verified,flush=True)
res={'51site':{'settings_with_multiplicity':len(A),'field':64,'degree':1,'exact_marginal_cells':checks,'min_local_symbol_probability':'3/64','local_multiplicities':m.tolist()},'4site_3local':{'settings_with_multiplicity':len(B),'field':32,'degree':2,'exact_marginal_cells':checks3,'supports':len(supports),'free_coordinates_recovered':verified,'min_local_symbol_probability':'1/32'},'noise':'full conditional averaged scores: each coordinate with r trace indices has exact independent-block factor 2^r; no spectator subtraction','python':sys.version,'numpy':np.__version__}
(D/'r11_balanced_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2),flush=True)
