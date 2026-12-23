import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares
from r03_exact_ring import A,B
A=np.array(A,float)/20; B=np.array(B,float)/20
w,V=eigh(A+B); U=(V*np.exp(-1j*w))@V.T
wB,VB=eigh(B); wA=np.diag(A)
def make(x,k):
 a=np.r_[x[:k-1],1-x[:k-1].sum()]; b=np.r_[x[k-1:],1-x[k-1:].sum()]
 R=(VB*np.exp(-1j*b[0]*wB))@VB.T
 for aa,bb in zip(a,b[1:]): R=(R*np.exp(-1j*aa*wA))@((VB*np.exp(-1j*bb*wB))@VB.T)
 return R,a,b
def fun(x,k):
 R,_,_=make(x,k);D=R-U;return np.r_[D.real.ravel(),D.imag.ravel()]
rng=np.random.default_rng(5)
for k,n in [(2,25),(3,30),(4,5)]:
 best=1e9
 for i in range(n):
  x=np.r_[np.ones(k-1)/k,np.ones(k)/(k+1)] if i==0 else rng.normal(0.3,1.6,2*k-1)
  r=least_squares(fun,x,args=(k,),max_nfev=100,ftol=1e-9)
  R,a,b=make(r.x,k); e=np.linalg.norm(R-U,2)
  if e<best:
   best=e;print(k,i,e,a,b,flush=True)
   np.savez('/tmp/uqs5_best'+str(k)+'.npz',a=a,b=b,e=e)
