#!/usr/bin/env python3
"""Multi-Matsubara finite-grid screened pairing eigenvalues with normal-Z feedback.
This is an explicit *reduced RPA/Migdal* model, not fully conserving microscopic ME.
"""
import numpy as np,json,math,time
from scipy.special import expit
from scipy.fft import fftn,ifftn
from scipy.sparse.linalg import LinearOperator,eigsh
from numpy.polynomial.legendre import leggauss
from pathlib import Path
B=Path(__file__).resolve().parent.parent; R=B/'results'; P=json.load(open(R/'r09_static_screen.json'))
KT=8.617333262145e-5*300; beta=1/KT;nu1=2*math.pi*KT; Om=.112;lam=5.2;NF=P['NF_eV_inverse'];mu=P['mu_eV'];hop=.8;NB=3

def theta(q,s):
 a=np.ones_like(q)
 for n in range(1,max(25,math.ceil(16/s))):a+=2*np.exp(-.5*s*s*n*n)*np.cos(n*q)
 return a

def compute(N=32,M=6,nt=120,tol=3e-6):
 t0=time.perf_counter();k=2*np.pi*np.arange(N)/N
 eps=-2*hop*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
 f=expit(-beta*eps);wg=f*(1-f)/KT;wg/=wg.mean()
 L=2*M;chi=np.zeros((L,N,N,N))
 tau_g,ww=leggauss(nt);tau=(tau_g+1)*beta/4;wt=ww*beta/4
 for ti,wi in zip(tau,wt):
  A=expit(-beta*eps)*np.exp(ti*eps);Bq=expit(beta*eps)*np.exp(-ti*eps)
  corr=ifftn(np.conj(fftn(A))*fftn(Bq)).real/N**3
  chi+=4*NB*wi*np.cos(2*np.pi*np.arange(L)[:,None,None,None]*ti/beta)*corr[None,:,:,:]
 qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
 H=theta(qx,.4)[:,None,None]*theta(qy,2.6)[None,:,None]*theta(qy,2.6)[None,None,:]
 c0=np.tile(chi[0],(4,1,1));Karr=[]
 for l in range(L):
  ch=np.tile(chi[l],(4,1,1));KL=lam*H*Om**2/(Om**2+(nu1*l)**2+Om**2*lam*H/NF*np.maximum(0,c0-ch))
  Karr.append(KL)
 KK=np.stack(Karr);KF=fftn(KK,axes=(-3,-2,-1));Nq=np.prod(H.shape)
 w=np.tile(wg,(4,1,1));fw=fftn(w)
 convw=ifftn(KF[:M]*fw[None,:,:,:],axes=(-3,-2,-1)).real/Nq
 Z=np.empty_like(convw)
 for n in range(M): Z[n]=1+(convw[0]+2*convw[1:n+1].sum(axis=0))/(2*n+1)
 g=np.sqrt(w[None,:,:,:]/((2*np.arange(M)[:,None,None,None]+1)*Z))
 ind=np.arange(4*N)
 def proj(a):
  a=a.reshape((M,4*N,N,N));a=.5*(a-np.roll(a,2*N,axis=1));a=.5*(a+a[:,(-ind)%(4*N),:,:]);return a
 Wfft=np.empty((M,M,*H.shape),dtype=np.complex128)
 Wfftref=np.empty_like(Wfft)
 # ref uses same temperature-dependent normal-Z? Use ref Z (undressed), separate below.
 for i in range(M):
  for j in range(M):Wfft[i,j]=KF[abs(i-j)]+KF[i+j+1]
 def op(arrFF):
  def mv(x):
   v=proj(x);V=fftn(g*v,axes=(-3,-2,-1));Y=np.einsum('ijxyz,jxyz->ixyz',arrFF,V,optimize=True)
   yy=ifftn(Y,axes=(-3,-2,-1)).real/Nq
   return proj(g*yy).ravel()
  return LinearOperator((M*Nq,M*Nq),matvec=mv,dtype=np.float64)
 u=np.cos(qx)[:,None,None];u=np.broadcast_to(u,H.shape)
 v0=np.zeros((M,*H.shape));v0[0]=np.sqrt(w*Z[0])*u
 v0=proj(v0).ravel();v0/=np.linalg.norm(v0)
 eig,ev=eigsh(op(Wfft),k=1,which='LA',v0=v0,tol=tol,maxiter=100)
 return {'N_theta':N,'positive_matsubara_count':M,'tau_nodes':nt,'top_dressed_reduced_eigenvalue':float(eig[0]),
         'chi0_forward':float(chi[0,0,0,0]),'Zn0_min':float(Z[0].min()),'Zn0_max':float(Z[0].max()),
         'Znlast_min':float(Z[-1].min()),'Znlast_max':float(Z[-1].max()),'wall_seconds':time.perf_counter()-t0,
         'scope':'finite M positive-Matsubara linearized screened one-loop Fermi-weight model; normal Z is recomputed from same screened kernel; neither infinite Matsubara nor fully conserving vertex.'}

if __name__=='__main__':
 data=[]
 for n,M,nt in [(24,2,80),(24,4,96),(24,6,112),(24,8,128),(32,2,96),(32,4,112),(32,6,128),(48,4,144),(48,8,160),(64,6,160)]:
  vv=compute(n,M,nt)
  print('N',n,'M',M,'eig',vv['top_dressed_reduced_eigenvalue'],'sec',round(vv['wall_seconds'],2),flush=True)
  data.append(vv)
  (R/'r09_multifrequency_eigen.json').write_text(json.dumps(data,indent=2))
