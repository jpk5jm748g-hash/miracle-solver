#!/usr/bin/env python3
"""Symmetry-projected explicitly correlated Gaussian H2 Ritz calculation (atomic units)."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, scipy.linalg as la
from scipy.special import erf
import csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; F=ROOT/'figures'
REF=-1.1744759314002167; R0=1.4011; EH=27.211386245988

def boys(t):
 t=np.maximum(t,0); z=np.sqrt(np.maximum(t,1e-30)); return np.where(t<1e-7,1-t/3+t*t/10,.5*np.sqrt(np.pi)*erf(z)/z)
def inv(A):
 det=A[...,0,0]*A[...,1,1]-A[...,0,1]**2; out=np.empty_like(A); out[...,0,0]=A[...,1,1]/det; out[...,1,1]=A[...,0,0]/det; out[...,0,1]=out[...,1,0]=-A[...,0,1]/det; return out,det
def mv(A,b):return np.einsum('...ij,...j->...i',A,b)
def dot(a,b):return np.sum(a*b,axis=-1)
def params(p,R):
 a,d,c,z1,z2=p.T; A=np.zeros((len(p),2,2)); A[:,0,0]=a+c; A[:,1,1]=d+c; A[:,0,1]=A[:,1,0]=-c; b=np.stack([a*z1*R/2,d*z2*R/2],axis=-1); return A,b
def prim(A,b,C,d,R):
 Ai,ad=inv(A); Ci,cd=inv(C); B=A+C; Bi,bd=inv(B); v=b+d; m=mv(Bi,v)
 S=np.exp(.75*(np.log(4*ad)+np.log(4*cd))-1.5*np.log(bd)+dot(v,m)-dot(b,mv(Ai,b))-dot(d,mv(Ci,d)))
 K=3*np.einsum('...ij,...jk,...ki->...',A,C,Bi)+2*dot(mv(A,m)-b,mv(C,m)-d); V=np.zeros_like(S)
 for i in [0,1]:
  alpha=1/Bi[...,i,i]
  for z in [-R/2,R/2]:V-=2*np.sqrt(alpha/np.pi)*boys(alpha*(m[...,i]-z)**2)
 alpha=1/(Bi[...,0,0]+Bi[...,1,1]-2*Bi[...,0,1]); V+=2*np.sqrt(alpha/np.pi)*boys(alpha*(m[...,0]-m[...,1])**2)
 return S,S*(K+V+1/R),S*(m[...,0]+m[...,1])
def raw(p,q,R,parity=1,pairwise=False):
 A,b=params(p,R); C,d=params(q,R)
 if not pairwise:A=A[:,None]; b=b[:,None]; C=C[None,:]; d=d[None,:]
 S=H=Z=0.
 for swap in [False,True]:
  CC=C[...,::-1,::-1] if swap else C; dd=d[...,::-1] if swap else d
  for sign in [1,-1]:
   s,h,z=prim(A,b,CC,sign*dd,R); w=1 if sign==1 else parity; S=S+w*s; H=H+w*h; Z=Z+w*z
 return S/4,H/4,Z/4

def pool(seed=1512,n=1800):
 rng=np.random.default_rng(seed); p=[]
 for _ in range(n):
  a,d=np.exp(rng.uniform(np.log(.06),np.log(30),2)); c=0 if rng.random()<.15 else np.exp(rng.uniform(np.log(.012),np.log(12))); z1,z2=rng.choice([-1.,1.],2) if rng.random()<.72 else rng.uniform(-1.5,1.5,2); p.append([a,d,c,z1,z2])
 for a in [.09,.2,.45,1.,2.3,6,18,55]:
  for d in [.09,.2,.45,1.,2.3,6,18,55]:
   for c in [0,.08,.35,1.5,6]:
    for z in [-1.,1.]:p.append([a,d,c,1.,z])
 return np.array(p)
def select(p,R,nmax):
 s,h,_=raw(p,p,R,pairwise=True); keep=s>1e-12; p=p[keep]; s=s[keep]; h=h[keep]; n=len(p); norm=np.sqrt(s); diag=h/s; idx=int(np.argmin(diag)); chosen=[]; Q=np.zeros((n,nmax)); HH=np.zeros((n,nmax)); G=np.zeros((nmax,nmax))
 for k in range(nmax):
  old=Q[idx,:k].copy(); hv=HH[idx,:k].copy(); rem=1-dot(old,old); assert rem>1e-8
  ov,hvnew,_=raw(p,p[idx:idx+1],R); ov=ov[:,0]/(norm*norm[idx]); hvnew=hvnew[:,0]/(norm*norm[idx]); Q[:,k]=(ov-Q[:,:k]@old)/np.sqrt(rem); HH[:,k]=(hvnew-HH[:,:k]@old)/np.sqrt(rem)
  G[:k,k]=G[k,:k]=(hv-G[:k,:k]@old)/np.sqrt(rem); G[k,k]=(diag[idx]-2*dot(old,hv)+old@G[:k,:k]@old)/rem; chosen.append(idx)
  ev,c=la.eigh(G[:k+1,:k+1],subset_by_index=[0,0]); E=ev[0]; psi=c[:,0]
  if k+1 in [1,8,16,32,64,96,128,160,192,nmax]:print('ECG',k+1,E,E-REF,flush=True)
  remall=1-np.sum(Q[:,:k+1]**2,axis=1); residual=HH[:,:k+1]@psi-E*(Q[:,:k+1]@psi); score=residual**2/np.maximum(.1,diag-E)/np.maximum(remall,1e-12)**.25; score[(remall<1e-7)|(~np.isfinite(score))]=-np.inf; score[chosen]=-np.inf; idx=int(np.argmax(score))
 return p[chosen]
def ritz(p,R,parity=1):
 sr,hr,_=raw(p,p,R,parity); scale=np.sqrt(np.maximum(np.diag(sr),1e-300)); s=sr/scale[:,None]/scale[None,:]; s=(s+s.T)/2; ev,U=la.eigh(s); keep=ev>1e-9; X=(U[:,keep]/np.sqrt(ev[keep]))/scale[:,None]; H=X.T@hr@X; H=(H+H.T)/2; E,C=la.eigh(H); return E,X@C,{'rank':int(keep.sum()),'min_overlap':float(ev[0]),'orth_residual':float(np.max(abs(X.T@sr@X-np.eye(keep.sum()))))}
def main():
 p=select(pool(),R0,192); np.savetxt(D/'ecg_basis.csv',p,delimiter=',',header='a,d,c,z1,z2',comments=''); rows=[]
 for n in [8,16,32,64,96,128,160,192]:
  E,C,diag=ritz(p[:n],R0); rows.append({'N':n,'E_Eh':float(E[0]),'error_Eh':float(E[0]-REF),**diag}); print('direct',rows[-1],flush=True)
 response=[]
 for R in [1.3011,1.3511,R0,1.4511,1.5011]:
  E,C,diag=ritz(p,R); ss,_,_=raw(p,p,R,-1,pairwise=True); po=p[ss>1e-10]; eo,co,od=ritz(po,R,-1); _,_,Z=raw(p,po,R,-1); d=C[:,0]@Z@co; gap=eo-E[0]; assert np.min(gap)>0; alpha=2*np.sum(d*d/gap); response.append({'R_bohr':R,'E_Eh':float(E[0]),'alpha_parallel_au':float(alpha),'lowest_odd_gap_Eh':float(gap.min()),'even_rank':diag['rank'],'odd_rank':od['rank']}); print('response',response[-1],flush=True)
 A=np.diag([.7,1.3]); b=np.array([.2,-.3]); s,_,_=prim(A,b,A,b,R0); assert abs(s-1)<1e-14
 for name,data in [('ecg_convergence.csv',rows),('ecg_response.csv',response)]:
  with (D/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
 out={'reference_Eh':REF,'R_bohr':R0,'variational':rows,'response':response,'alpha_derivative_central_au_per_bohr':(response[3]['alpha_parallel_au']-response[1]['alpha_parallel_au'])/.1,'alpha_derivative_wide_au_per_bohr':(response[4]['alpha_parallel_au']-response[0]['alpha_parallel_au'])/.2}; (D/'ecg_results.json').write_text(json.dumps(out,indent=2))
 plt.figure(figsize=(6,3.3));plt.semilogy([x['N'] for x in rows],[x['error_Eh']*EH for x in rows],'o-',label='ECG benchmark discrepancy');plt.axhline(.020158*EH,ls='--',color='gray',label='V1 s-Gaussian FCI');plt.xlabel('Symmetry-projected basis functions');plt.ylabel('Energy discrepancy (eV)');plt.legend();plt.tight_layout();plt.savefig(F/'ecg_convergence.pdf');plt.close()
if __name__=='__main__':main()
