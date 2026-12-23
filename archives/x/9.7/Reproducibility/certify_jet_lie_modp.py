#!/usr/bin/env python3
"""Proof certificate: Lie rank of finite-dimensional open angular-chain
D, cos(theta), and sin(2 theta) via exact modular commutator closure.
All seed matrices have INTEGER real/imaginary components. Rank mod p = N^2
implies rank over Q = N^2. Does not certify nonzero hardware couplings.
"""
from collections import deque
from pathlib import Path
import numpy as np,json,time
PTH=Path(__file__).resolve().parent
p=1000003

def closure(N):
 ns=np.arange(-N//2,N//2,dtype=np.int64)
 # Skew-Hermitian A=i D, B=i*X1; C real antisymmetric for i*sin(2theta)
 r=np.zeros((N,N),np.int64); d=np.diag(ns*(ns+1))%p
 zr=np.zeros((N,N),np.int64)
 bx=np.zeros((N,N),np.int64)
 for i in range(N-1):bx[i,i+1]=bx[i+1,i]=1
 cs=np.zeros((N,N),np.int64)
 for shift, amp in ((2,480000),(4,-1200),(6,1)):
  for i in range(N-shift):cs[i,i+shift]=amp;cs[i+shift,i]=-amp
 seeds=[(zr,d),(zr,bx),(cs,zr)]
 def br(X,Y):
   ar,ai=X; br,bi=Y
   zrr=(ar@br-ai@bi-br@ar+bi@ai)%p
   zii=(ar@bi+ai@br-br@ai-bi@ar)%p
   return zrr,zii
 def vec(x):return np.r_[x[0].ravel(),x[1].ravel()].copy()%p
 def mat(v):return v[:N*N].reshape(N,N),v[N*N:].reshape(N,N)
 basis={}; queue=deque();steps=0;seq=[]
 def add(x):
  nonlocal steps
  v=vec(x)
  for ix,b in basis.items():
   c=v[ix]
   if c:v=(v-c*b)%p
  piv=np.flatnonzero(v)
  if len(piv):
   ix=int(piv[0]);v=v*pow(int(v[ix]),p-2,p)%p
   basis[ix]=v
   queue.append(mat(v))
   seq.append(ix)
   return True
  return False
 for A in seeds:add(A)
 tic=time.monotonic()
 while queue and len(basis)<N*N:
  x=queue.popleft()
  for A in seeds:
   steps+=1
   add(br(x,A))
   if len(basis)==N*N:break
 return {'N':N,'prime':p,'exact_rank_mod_p':len(basis),'dimension_uN':N*N,
 'exact_full_uN_proof_for_ideal_truncated_generators':len(basis)==N*N,
 'brackets_computed':steps,'pivot_columns':seq,'time_seconds':round(time.monotonic()-tic,3)}

results=[]
for n in (4,6,8,10,12):
 x=closure(n);results.append(x)
 print('EXACT',n,x['exact_rank_mod_p'],'/',n*n,'brackets',x['brackets_computed'],'s',x['time_seconds'],flush=True)
(PTH/'jet_lie_certificate.json').write_text(json.dumps({'generators':'integer anti-Hermitian i*diag(n(n+1)), i*(nearest-neighbor real symmetric), jet sine(2,4,6) antisymmetric with thin-ring exact rational coefficients [480000,-1200,1] at R/a=20; exact u(N) rank over F_1000003 certifies rank over Q','proof_logic':'The rational span of iterated generator commutators reduces modulo p onto all anti-Hermitian generator entries, hence has dimension at least N^2 over Q, equal to maximal Lie(u(N)) dimension.','results':results},indent=2))
