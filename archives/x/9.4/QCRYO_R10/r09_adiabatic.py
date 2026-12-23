#!/usr/bin/env python3
"""Numerical superadiabatic residual on a compact charge lattice; not interval validated.
The full-space residual identity is derived in the manuscript. Chebyshev derivatives are numerical.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='1'
import numpy as np, json, sys,time
from scipy.sparse.linalg import eigsh,splu
from scipy.sparse import csc_matrix
from scipy.optimize import brentq
from scipy.integrate import simpson
from numpy.polynomial.chebyshev import chebfit,chebder,chebval,chebint
from r06_bridge import matrices,fold
from r08_gate_residual import labels
from pathlib import Path
P=Path(__file__).resolve().parent
T=80.;D=100.
# s vanishes quadratically at endpoints, nearly original peak profile

def pulse(t):
 s=np.sin(np.pi*t/T);return s*(1-(1-s)**8)

def calc(lam,n,m,N,correct=False):
 x=-np.cos(np.pi*np.arange(N+1)/N); ts=(x+1)*T/2; s=pulse(ts); results=[]; energies=[]
 def deriv(v):return chebval(x,chebder(chebfit(x,v,N),axis=0)).T*2/T
 def integrate(v):
  a=chebint(chebfit(x,v,N),axis=0);return (chebval(1.,a)-chebval(-1.,a))*T/2
 for p,q in [(1,1),(1,-1),(-1,-1)]:
  H,L,V=matrices(n,m,p,q,D); u=[];e=[];res=[];solvers=[];Hs=[];v0=np.ones(H.shape[0]);v0/=np.linalg.norm(v0)
  for a in s:
   M=(H+lam*a*a*L+np.sqrt(lam*D/2)*a*V).tocsc();w,z=eigsh(M,k=1,which='SA',tol=3e-13,v0=v0); z=z[:,0];z*=np.sign(z@v0);v0=z;u.append(z);e.append(w[0]);res.append(np.linalg.norm(M@z-w[0]*z))
   if correct:
    K=(2*np.pi*M).tocsc();K.setdiag(K.diagonal()-2*np.pi*w[0]);j=np.argmax(abs(z));K[j,j]+=1.;solvers.append(splu(K));Hs.append(M)
  e=np.array(e);energies.append(e)
  if not correct:continue
  u=np.array(u);up=deriv(u);v=u.astype(complex);rows=[];lext=labels(n+1,m+1,p,q);ix={a:i for i,a in enumerate(lext)};take=np.array([ix[a] for a in labels(n,m,p,q)]);HH,LL,VV=matrices(n+1,m+1,p,q,D)
  for it in range(4):
   vp=deriv(v);w=v-u;a=1j*np.einsum('ij,ij->i',up,w);new=[]
   for i in range(len(ts)):
    rhs=1j*vp[i]+a[i]*w[i];rhs-=u[i]*(u[i]@rhs);z=solvers[i].solve(rhs.real)+1j*solvers[i].solve(rhs.imag);z-=u[i]*(u[i]@z);new.append(z)
   v=u+np.array(new)
   vp=deriv(v);a=1j*np.einsum('ij,ij->i',up,v-u);r=[];outside=[]
   for i,ss in enumerate(s):
    z=np.zeros(len(lext),complex);z[take]=v[i];Kz=2*np.pi*((HH+lam*ss*ss*LL+np.sqrt(lam*D/2)*ss*VV)@z-e[i]*z);rhs=-Kz;rhs[take]+=1j*vp[i]+a[i]*v[i];r.append(np.linalg.norm(rhs));Kz[take]=0;outside.append(np.linalg.norm(Kz))
   rows.append(dict(order=it+1,residual_integral=float(integrate(r)),max_residual=float(max(r)),outward_integral=float(integrate(outside)),endpoint_mismatch=max(float(np.linalg.norm(v[0]-u[0])),float(np.linalg.norm(v[-1]-u[-1]))),phase=float(np.real(integrate(2*np.pi*(e-e[0])+a))),imag_phase=float(np.imag(integrate(a))),max_eigen_residual=max(res)))
  # Export candidate polynomial coefficients for independent rational verifier.
  b=np.sqrt(lam*D/2)*s; fac=(1-x*x)**2; bf=np.empty_like(b);bf[1:-1]=b[1:-1]/fac[1:-1];bf[[0,-1]]=np.sqrt(lam*D/2)*np.pi**2/2
  wts=np.array([(1 if aa==0 else 2)*(1 if bb==0 else 2) for mm,aa,bb in labels(n,m,p,q)])
  # exact verifier treats each folded amplitude as the amplitude of each signed charge representative.
  np.savez_compressed(P/f'r09_candidate_{p}_{q}.npz',v=chebfit(x,v/np.sqrt(wts)[None,:],48),ef=chebfit(x,e+a.real/(2*np.pi),48),bf=chebfit(x,bf,44),n=n,m=m,p=p,q=q)
  results.append(dict(parity=[p,q],dimension=len(u[0]),iterations=rows));print(results[-1],flush=True)
 phase=2*np.pi*integrate(energies[0]-2*energies[1]+energies[2]);return phase,results
if __name__=='__main__':
 n,m,N=map(int,sys.argv[1:4]);lam=float(sys.argv[4]) if len(sys.argv)>4 else brentq(lambda z:calc(z,9,3,24)[0]+np.pi,.43,.48,xtol=2e-10);print('lambda',lam,flush=True);ph,res=calc(lam,n,m,N,True);out=dict(lam=lam,n=n,m=m,cheb_intervals=N,adiabatic_phase=float(ph),sectors=res);(P/f'r09_adiabatic_n{n}_m{m}_N{N}.json').write_text(json.dumps(out,indent=2));print('done',ph,flush=True)
