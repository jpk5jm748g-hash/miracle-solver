import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares
from r03_exact_ring import A,B
A=np.array(A,float)/20; B=np.array(B,float)/20
w,V=eigh(A+B); U=(V*np.exp(-1j*w))@V.T
wB,VB=eigh(B); wA=np.diag(A)
rng=np.random.default_rng(43)
for s in ['BABAB','ABABA','BABABA','ABABABA','BABABAB']:
 def make(x):
  R=np.eye(16,dtype=complex)
  for c,t in zip(s,x):
   if c=='A': R=R*np.exp(-1j*t*wA)
   else: R=R@((VB*np.exp(-1j*t*wB))@VB.T)
  return R
 def fun(x):
  D=make(x)-U;return np.r_[D.real.ravel(),D.imag.ravel()]
 best=1e9
 for i in range(55):
  x=np.array([1/s.count(c) for c in s]) if i==0 else rng.uniform(-2,2,len(s))
  r=least_squares(fun,x,max_nfev=120,ftol=1e-9)
  e=np.linalg.norm(make(r.x)-U,2)
  if e<best:
   best=e; print(s,i,e,r.x,flush=True)
   np.savez('/tmp/uqs5_'+s+'.npz',x=r.x,e=e)
  if best<.003: break
