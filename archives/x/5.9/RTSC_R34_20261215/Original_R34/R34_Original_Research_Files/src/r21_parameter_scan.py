#!/usr/bin/env python3
"""2500+ momentum DOF scan with Coulomb and the exact LF projected V(r)."""
from r21_microscopic_witness import setup,KB,T,DENSITY,TX
import numpy as np,json
from scipy.optimize import brentq
from scipy.special import expit
from scipy.sparse.linalg import eigsh,LinearOperator
from pathlib import Path

def eig(N,sigma,g,Omega=.3):
 a=setup(N,sigma,g,Omega,tx=TX);eps=a['eps'];th=KB*T
 mu=brentq(lambda u:2*expit((u-eps)/th).mean()-DENSITY,-4,4)
 xi=np.abs(eps-mu);chi=np.where(xi>1e-12,np.tanh(xi/(2*th))/(2*np.maximum(xi,1e-12)),1/(4*th))
 s=np.sqrt(chi);V=a['V']
 def mv(x):
  y=x.reshape((N,N,N))*s
  return (-np.fft.ifftn(V*np.fft.fftn(y)).real*s).reshape(-1)
 op=LinearOperator((N**3,N**3),matvec=mv,dtype=float)
 val=float(eigsh(op,k=1,which='LA',tol=3e-9)[0][-1])
 return dict(sigma=sigma,g=g,omega=Omega,N=N,lambda_pairing_300K=val,
    onsite_U=a['V'][0,0,0],t_vac_x=a['hopping'][0],
    stiffness_proxy_only='none')
if __name__=='__main__':
 rows=[]
 for sig in (.15,.25,.35,.5,.85):
  for g in (.20,.24,.28,.32,.36):
   a=eig(24,sig,g);rows.append(a)
   print(sig,g,round(a['lambda_pairing_300K'],6),round(a['onsite_U'],6),flush=True)
 (Path(__file__).resolve().parent.parent/'results'/'r21_param_scan.json').write_text(json.dumps(rows,indent=2))
