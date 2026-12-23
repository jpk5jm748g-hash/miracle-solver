"""Finite-matrix algebraic verification of R16 trace-class bound."""
import numpy as np
from scipy.linalg import expm

def check(seed):
 rng=np.random.default_rng(seed); n=12; m=8; a=2
 h=np.diag(rng.normal(size=n)).astype(complex)
 for j in range(n-1):
  v=.4*np.exp(1j*rng.uniform(-np.pi,np.pi));h[j,j+1]=v;h[j+1,j]=v.conjugate()
 hs=h[:m,:m]; t=.8
 u=expm(-1j*h*t); us=np.zeros((n,n),complex);us[:m,:m]=expm(-1j*hs*t)
 q=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));q=q@q.conj().T;ev=np.linalg.eigvalsh(q).max(); gamma=q/ev
 o=np.zeros((n,n),complex);o[a,a]=1;o[a+1,a+1]=-.7
 x=u.conj().T@o@u; y=us.conj().T@o@us
 delta=abs(np.trace(gamma@(x-y)))
 epsilon=np.linalg.norm((u.conj().T-us.conj().T)[:,a:a+2],2)
 rhs=2*np.linalg.norm(o,ord='nuc')*epsilon
 assert delta<=rhs+1e-12,(delta,rhs)
 return float(delta),float(rhs)
if __name__=='__main__':
 for seed in range(12):print(seed,*check(seed))
