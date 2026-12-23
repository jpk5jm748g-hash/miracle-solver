#!/usr/bin/env python3
"""Largest linearized pairing eigenvalue of the *same* projected microscopic V(r)."""
from r21_microscopic_witness import setup,DENSITY,KB
from scipy.optimize import brentq
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
import numpy as np, json
from pathlib import Path

def leading(N,T):
 a=setup(N);eps=a['eps'];th=KB*T
 mu=brentq(lambda x:2*expit((x-eps)/th).mean()-DENSITY,-4,4)
 xi=eps-mu;z=np.abs(xi);chi=np.where(z<1e-9,1/(4*th),np.tanh(z/(2*th))/(2*np.maximum(z,1e-12)))
 s=np.sqrt(chi);V=a['V'];nn=N**3
 def matvec(x):
  f=x.reshape((N,N,N))*s
  out=-np.fft.ifftn(V*np.fft.fftn(f)).real*s
  return out.reshape(-1)
 H=LinearOperator((nn,nn),matvec=matvec,dtype=float)
 vals,vec=eigsh(H,k=1,which='LA',tol=1e-11,maxiter=200,ncv=16)
 lam=float(vals[-1]);q=vec[:,-1]
 resid=float(np.linalg.norm(matvec(q)-lam*q))
 return dict(N=N,T=T,mu=mu,eigenvalue=lam,eigen_residual=resid)

if __name__=='__main__':
 out=[]
 for N in (24,32,48,64):
  for t in (300,600,1000):
   r=leading(N,t);out.append(r);print(r,flush=True)
 r=brentq(lambda tt:leading(32,tt)['eigenvalue']-1,300,1800,xtol=2e-6)
 print('MFC_Tc_N32',r)
 (Path(__file__).resolve().parent.parent/'results'/'r21_pairing_linear.json').write_text(json.dumps({'grid':out,'estimated_meanfield_Tc_N32_K':r},indent=2))
