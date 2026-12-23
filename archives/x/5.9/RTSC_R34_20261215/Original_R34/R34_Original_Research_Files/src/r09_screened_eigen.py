#!/usr/bin/env python3
"""R09 first Matsubara block's maximum screened eigenvalue in odd-half-translation sector.
This is NOT the full Matsubara / Nambu / microscopic pairing eigenvalue.
"""
import numpy as np,json,math,time
from pathlib import Path
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from scipy.fft import fftn,ifftn
from scipy.sparse.linalg import LinearOperator,eigsh
B=Path(__file__).resolve().parent.parent;RES=B/'results';REF=json.load(open(RES/'r09_static_screen.json'))
T=300;KT=8.617333262145e-5*T;beta=1/KT;nu=2*math.pi*KT
hop=.8;NB=3;mu=REF['mu_eV'];NF=REF['NF_eV_inverse'];Om=.112;lam=5.2

def th(q,s):
 a=np.ones_like(q)
 for n in range(1,max(25,math.ceil(16/s))):a+=2*np.exp(-.5*s*s*n*n)*np.cos(n*q)
 return a

def calc(N=32,nt=128,tol=1e-7):
 t0=time.time();k=2*np.pi*np.arange(N)/N
 ex=-2*hop*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
 ff=expit(-beta*ex); ww0=ff*(1-ff)/KT;ww0/=ww0.mean()
 tau_g,w_g=leggauss(nt);tau=(tau_g+1)*beta/4;w_tau=w_g*beta/4
 c0=np.zeros_like(ex);c1=np.zeros_like(ex)
 for taui,wi in zip(tau,w_tau):
  A=expit(-beta*ex)*np.exp(taui*ex);BB=expit(beta*ex)*np.exp(-taui*ex)
  C=ifftn(np.conj(fftn(A))*fftn(BB)).real/N**3
  c0+=4*NB*wi*C
  c1+=4*NB*wi*math.cos(nu*taui)*C
 ny=N;nx=4*N
 qx=2*np.pi*np.arange(nx)/nx;qy=2*np.pi*np.arange(N)/N
 H=th(qx,.4)[:,None,None]*th(qy,2.6)[None,:,None]*th(qy,2.6)[None,None,:]
 chi0=np.tile(c0,(4,1,1));chi1=np.tile(c1,(4,1,1))
 K0=lam*H
 Kn=lam*H*Om*Om/(Om*Om+nu*nu+Om*Om*lam*H/NF*np.maximum(0,chi0-chi1))
 Kref=lam*H*(1+Om*Om/(Om*Om+nu*nu));Kdyn=K0+Kn
 w=np.tile(ww0,(4,1,1));Zh=ifftn(fftn(w)*fftn(H)).real/(nx*N*N)
 Z=1+lam*Zh;Zinv=np.sqrt(w/Z)
 # Matrix-free B = sqrt(w/Z) [K * (sqrt(w/Z) f)], with Haar-normalized convolution.
 def proj(x):
  a=x.reshape((nx,N,N))
  a=.5*(a-np.roll(a,nx//2,axis=0))
  # even x under kx -> -kx (spin singlet trial sector)
  a=.5*(a+a[np.mod(-np.arange(nx),nx),:,:])
  return a
 def operator(kernel):
  kernel_fft=fftn(kernel)
  def mvec(x):
   xx=proj(x);Kconv=ifftn(fftn(Zinv*xx)*kernel_fft).real/(nx*N*N)
   return proj(Zinv*Kconv).ravel()
  return LinearOperator((nx*N*N,nx*N*N),matvec=mvec,dtype=np.float64)
 u=np.cos(qx)[:,None,None]*np.ones((1,N,N))
 f=proj(np.sqrt(w*Z)*u) # finite even when far-from-Fermi occupations underflow
 u0=f.ravel()/np.linalg.norm(f)
 eval_ref,v_ref=eigsh(operator(Kref),k=1,which='LA',v0=u0,tol=tol,maxiter=150,return_eigenvectors=True)
 eval_dyn,v_dyn=eigsh(operator(Kdyn),k=1,which='LA',v0=u0,tol=tol,maxiter=250,return_eigenvectors=True)
 return dict(N_theta=N,Nx_physical=nx,nt=nt,reference_top_eig=float(eval_ref[0]),dressed_top_eig=float(eval_dyn[0]),
             wall_secs=time.time()-t0,model='one-frequency n=0 block only, frozen normal Z, finite FFT grid; even kx and odd half-translation channel',
             lam_margin=float(eval_dyn[0])-1)

if __name__=='__main__':
 data=[]
 for n,nt in [(24,96),(32,128),(48,160),(64,192),(96,224)]:
  vv=calc(n,nt)
  print('N',n,'reference_eig',vv['reference_top_eig'],'dressed_eig',vv['dressed_top_eig'],'t',vv['wall_secs'],flush=True)
  data.append(vv)
 (RES/'r09_screened_firstblock_eigen.json').write_text(json.dumps(data,indent=2))
