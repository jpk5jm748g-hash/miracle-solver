"""Lie rank on J-invariant angular truncations: compare real screened cosine
control to an additional independent common sin(2theta) electrode quadrature.
Not a physical hardware gate simulation or continuous-mode controllability proof.
"""
import numpy as np,json
from pathlib import Path
P=Path(__file__).resolve().parent

def basis_rank(N,which='sin2'):
 ns=np.arange(-N//2,N//2)
 D=np.diag(ns*(ns+1)/2.).astype(complex)
 X=np.zeros((N,N),complex)
 S=np.zeros((N,N),complex)
 for i,n in enumerate(ns):
  for j,m in enumerate(ns):
   if abs(n-m)==1:X[i,j]=1
   if which=='sin2' and n-m==2:S[i,j]=-1j/2
   elif which=='sin2' and m-n==2:S[i,j]=1j/2
   elif which=='sin1' and n-m==1:S[i,j]=-1j/2
   elif which=='sin1' and m-n==1:S[i,j]=1j/2
   # sin2 theta Hermitian
 assert np.linalg.norm(S-S.conj().T)<1e-10
 start=[-1j*D,-1j*X,-1j*S]
 # anti Hermitian real vectorization
 def vec(A):return np.concatenate((A.real.ravel(),A.imag.ravel()))
 bases=[];mats=[]
 def add(A):
  v=vec(A)
  for b in bases:v-=np.dot(b,v)*b
  nv=np.linalg.norm(v)
  if nv>1e-8:
   bases.append(v/nv);mats.append(A/nv);return True
  return False
 for s in start:add(s)
 processed=set();ix=0
 while ix<len(mats) and len(mats)<N*N:
  A=mats[ix]
  for j in range(ix):
   C=A@mats[j]-mats[j]@A
   add(C)
   if len(mats)==N*N:break
  ix+=1
 return {'N':N,'which':which,'rank':len(mats),'dim_uN':N*N,'dim_suN':N*N-1,'full_controllable_on_finite_open_chain':len(mats)==N*N}

out=[]
for n in (4,6,8):
 for which in ('sin2','sin1'):
  st=basis_rank(n,which)
  out.append(st);print(st,flush=True)
(P/'lie_rank.json').write_text(json.dumps({'results':out},indent=2))
