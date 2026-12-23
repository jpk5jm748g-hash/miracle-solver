#!/usr/bin/env python3
"""Perron/Collatz two-sided finite GRID spectral enclosures for the R09
screened positive-kernel, Coulomb-FREE, unrestricted pairing operator.
No rigorous floating-point interval arithmetic, no continuum/no Coulomb conclusions.
"""
from pathlib import Path
import math,json,time
import numpy as np
from scipy.special import expit
from scipy.fft import fftn, ifftn,fft,ifft
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parent.parent;RES=ROOT/'results'
ref=json.loads((RES/'r09_static_screen.json').read_text())
nu=2*np.pi*8.617333262145e-5*300
kt=8.617333262145e-5*300;beta=1/kt
Om=.112;lam=5.2;NF=ref['NF_eV_inverse'];mu=ref['mu_eV'];hop=.8;NB=3

def theta(q,s):
 return 1+2*sum(np.exp(-.5*s*s*n*n)*np.cos(n*q) for n in range(1,max(25,math.ceil(16/s))))

def run(N=32,M=6,nt=128,iterations=50):
 t0=time.time();k=2*np.pi*np.arange(N)/N
 eps=-2*hop*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
 f=expit(-beta*eps);w=f*(1-f)/kt;w/=w.mean()
 L=2*M;chi=np.zeros((L,N,N,N),float)
 nodes,ww=leggauss(nt);tau=(nodes+1)*beta/4;wt=ww*beta/4
 a=np.arange(L)
 for ti,wi in zip(tau,wt):
  A=expit(-beta*eps)*np.exp(ti*eps);BB=expit(beta*eps)*np.exp(-ti*eps)
  C=ifftn(np.conj(fftn(A))*fftn(BB)).real/N**3
  chi+=4*NB*wi*np.cos(2*np.pi*a*ti/beta)[:,None,None,None]*C[None]
 qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
 H=theta(qx,.4)[:,None,None]*theta(qy,2.6)[None,:,None]*theta(qy,2.6)[None,None,:]
 d=np.maximum(chi[0][None]-chi,0)
 ll=np.arange(L)[:,None,None,None]
 KK=lam*H[None]*Om**2/(Om**2+(nu*ll)**2+Om**2*lam*H[None]*np.tile(d,(1,4,1,1))/NF)
 if np.min(KK)<0:raise AssertionError('not positive')
 KF=fftn(KK,axes=(-3,-2,-1))
 w=np.tile(w,(4,1,1));Q=w.size
 convw=ifftn(KF[:M]*fftn(w)[None],axes=(-3,-2,-1)).real/Q
 Z=np.array([1+(convw[0]+2*sum(convw[1:n+1]))/(2*n+1) for n in range(M)])
 g2=w[None]/((2*np.arange(M)[:,None,None,None]+1)*Z)
 nfft=4*M;kernels=np.zeros((nfft,*H.shape),complex)
 kernels[0]=KF[0];kernels[1:L]=KF[1:L];kernels[-(L-1):]=KF[1:L][::-1]
 KF2=fft(kernels,axis=0,workers=-1)
 def action(h):
  v=fftn(g2*h,axes=(-3,-2,-1))
  ext=np.zeros((nfft,*H.shape),complex)
  ext[:M]=v[::-1];ext[M:2*M]=v
  conv=ifft(fft(ext,axis=0,workers=-1)*KF2,axis=0,workers=-1)[M:2*M]
  out=ifftn(conv,axes=(-3,-2,-1)).real/Q
  return out
 h=np.ones((M,*H.shape))
 checkpoints=[]
 for it in range(iterations+1):
  y=action(h)
  ratio=y/h
  if np.min(y)<=0: raise AssertionError('roundoff damaged positivity')
  if it in (0,1,2,4,8,16,32,50):
   checkpoints.append({'iteration':it,'collatz_min':float(np.min(ratio)),'collatz_max':float(np.max(ratio)),'spread':float(ratio.max()-ratio.min())})
  if it==iterations:break
  h=y/np.mean(y)
 out={'N':N,'M':M,'iterations':iterations,'nt':nt,'grid_dimension':int(M*Q),'leading_eigenvalue_collatz_lower_numeric':float(np.min(ratio)),'leading_eigenvalue_collatz_upper_numeric':float(np.max(ratio)),
      'checkpoints':checkpoints,'time_seconds':time.time()-t0,
      'qualification':'Analytically valid Collatz-Wielandt for positive exact grid matrix; finite-precision FFT ratios are not outward-rounded certified intervals; bare phonon-only, no Coulomb, no continuum and no vertex correction.'}
 print(json.dumps(out,indent=2),flush=True)
 return out

if __name__=='__main__':
 a=[run(24,6,iterations=32),run(32,6,iterations=50),run(48,6,iterations=50)]
 (RES/'r11_perron_bounds.json').write_text(json.dumps(a,indent=2))
