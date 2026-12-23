#!/usr/bin/env python3
"""Compact four-island bridge in parity sectors; numerical Ritz and adiabatic phase, no claim of interval or dynamical gate validation."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,json,sys
from scipy.sparse import diags,kron,eye,bmat,block_diag
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq
from scipy.integrate import simpson
from pathlib import Path
P=Path(__file__).resolve().parent;EC=.22311025;EJ=15.34756270;c=.8292431492647234

def fold(nmax,p,o):
 ns=np.arange(-2*nmax+o,2*nmax+1,2);ks=[];v=[]
 for n in ns:
  if n<0 or (n==0 and p==-1):continue
  ks.append(n);x=np.zeros(len(ns));x[ns==n]=1 if n==0 else 1/np.sqrt(2)
  if n:x[ns==-n]=p/np.sqrt(2)
  v.append(x)
 U=np.array(v).T;return ns,U,np.array(ks),U.T@((abs(ns[:,None]-ns[None,:])==2)*.5)@U

def matrices(nmax,mmax,p1,p2,D):
 f=[[fold(nmax,p,o) for p in (p1,p2)] for o in (0,1)];blocks=[];local=[];off=[]
 for m in range(-mmax,mmax+1):
  a,b=f[m%2];na,nb=len(a[2]),len(b[2]);C=kron(a[3],eye(nb))+kron(eye(na),b[3]);K=diags((EC*(a[2][:,None]**2+b[2][None,:]**2)+D*m*m).ravel());blocks.append(K-EJ*C);local.append((1+c)*C)
  if m<mmax:
   aa,bb=f[1-m%2];A=a[1].T@((abs(a[0][:,None]-aa[0][None,:])==1)*.5)@aa[1];B=b[1].T@((abs(b[0][:,None]-bb[0][None,:])==1)*.5)@bb[1];off.append(-2*kron(A,B))
 nb=len(blocks);V=bmat([[off[i] if j==i+1 else off[j].T if i==j+1 else 0*blocks[i] if i==j else None for j in range(nb)] for i in range(nb)],format='csr')
 return block_diag(blocks,format='csr'),block_diag(local,format='csr'),V

def study(D,n,m,steps,T=80):
 mats=[matrices(n,m,p,q,D) for p,q in [(1,1),(1,-1),(-1,1),(-1,-1)]];ts=np.linspace(0,T,steps);f=np.sin(np.pi*ts/T)**2
 def scan(lam,full=False):
  energies=[];gaps=[];res=[]
  for H,L,V in mats:
   y=[];g=[];r=[];v0=np.arange(1,H.shape[0]+1,dtype=float);v0/=np.linalg.norm(v0)
   for s in f:
    A=H+lam*s*L+np.sqrt(lam*D*s/2)*V
    w,u=eigsh(A,k=2,which='SA',tol=1e-10,v0=v0);v0=u[:,0]+.03*u[:,1];y.append(w[0]);g.append(w[1]-w[0]);r.append(float(np.max(np.linalg.norm(A@u-u*w,axis=0))))
   energies.append(y);gaps.append(min(g));res.append(max(r))
  en=np.array(energies);zz=en[3]-en[2]-en[1]+en[0];phase=2*np.pi*simpson(zz,x=ts)
  if full:
   tr=en[[1,2,3,3]]-en[[0,0,1,2]];b=np.sqrt(lam*D/2)
   return dict(lambda_GHz=lam,conditional_dynamic_phase_rad=phase,min_sector_gap_sample_GHz=min(gaps),max_eigenpair_residual_GHz=max(res),max_transition_shift_sample_MHz=float(1e3*np.max(abs(tr-tr[:,0,None]))),peak_bridge_EJ_GHz=b,peak_bridge_Ic_nA=4*np.pi*1.602176634e-19*b*1e18,common_cap_fF=2*(1.602176634e-19)**2/(6.62607015e-34*D*1e9)*1e15,dimensions=[x[0].shape[0] for x in mats],D_GHz=D,nmax=n,mmax=m,steps=steps,peak_ZZ_MHz=float(zz[len(ts)//2]*1000))
  return phase+np.pi
 lam=brentq(scan,.1,1.2,xtol=3e-8);return scan(lam,True)
if __name__=='__main__':
 D=float(sys.argv[1]);n=int(sys.argv[2]);m=int(sys.argv[3]);steps=int(sys.argv[4]);r=study(D,n,m,steps);print(json.dumps(r,indent=2),flush=True);(P/f'r06_bridge_D{D:g}_n{n}_m{m}_s{steps}.json').write_text(json.dumps(r,indent=2))
