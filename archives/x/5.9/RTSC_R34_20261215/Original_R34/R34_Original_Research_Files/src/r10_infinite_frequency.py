#!/usr/bin/env python3
"""R10: genuinely untruncated normal-Z Matsubara sequence on a fixed momentum grid;
FFT Toeplitz+Hankel frequency application, and a priori computable tail bounds.
Independent-electron RPA reference, NO vertex or material-level claim.
"""
from pathlib import Path
import numpy as np, json, math, time, sys
from scipy.special import expit
from scipy.fft import fftn, ifftn, fft, ifft
from scipy.sparse.linalg import LinearOperator,eigsh
from numpy.polynomial.legendre import leggauss
B=Path(__file__).resolve().parent.parent; R=B/'results';REF=json.loads((R/'r09_static_screen.json').read_text())
KT=8.617333262145e-5*300.;nu1=2*math.pi*KT;beta=1/KT
Om=.112;lam=5.2;NF=REF['NF_eV_inverse'];mu=REF['mu_eV'];hop=.8;NB=3

def theta(q,s):
 return 1+2*sum(np.exp(-.5*s*s*n*n)*np.cos(n*q) for n in range(1,max(25,math.ceil(16/s))))

def calc(N=24,M=16,nt=None,tol=1e-8,include_bound=True,sector="odd-even",mu_star=0.0,cutoff=.8):
 t0=time.perf_counter();nt=nt or max(128,2*M+36)
 k=2*np.pi*np.arange(N)/N
 eps=-2*hop*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
 f=expit(-beta*eps);w=f*(1-f)/KT;w/=w.mean()
 L=2*M; chi=np.zeros((L,N,N,N),float)
 nodes,ww=leggauss(nt);tau=(nodes+1)*beta/4;wt=ww*beta/4
 aa=np.arange(L)
 for ti,wi in zip(tau,wt):
  A=expit(-beta*eps)*np.exp(ti*eps);Bb=expit(beta*eps)*np.exp(-ti*eps)
  C=ifftn(np.conj(fftn(A))*fftn(Bb)).real/N**3
  chi+=4*NB*wi*np.cos(2*np.pi*aa*ti/beta)[:,None,None,None]*C[None]
 qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
 H=theta(qx,.4)[:,None,None]*theta(qy,2.6)[None,:,None]*theta(qy,2.6)[None,None,:]
 if H.min()<-1e-10: raise ValueError('H kernel not positive')
 c0=np.tile(chi[0],(4,1,1))
 fchi=np.tile(chi,(1,4,1,1))
 # The difference is pointwise >=0 exactly; round-off negative clipped as in R09.
 cc=np.maximum(0,c0[None]-fchi)
 l=np.arange(L)[:,None,None,None]
 KK=lam*H[None]*Om**2/(Om**2+(nu1*l)**2+Om**2*lam*H[None]*cc/NF)
 del fchi,cc,chi
 KF=fftn(KK,axes=(-3,-2,-1))
 w=np.tile(w,(4,1,1));Nq=w.size
 convw=ifftn(KF[:M]*fftn(w)[None],axes=(-3,-2,-1)).real/Nq
 Z=np.empty_like(convw)
 for n in range(M): Z[n]=1+(convw[0]+2*np.sum(convw[1:n+1],axis=0))/(2*n+1)
 assert np.min(Z)>=1-1e-9
 g=np.sqrt(w[None]/((2*np.arange(M)[:,None,None,None]+1)*Z))
 ind=np.arange(4*N)
 def proj(arr):
  a=arr.reshape((M,4*N,N,N))
  if sector=='full':return a
  if sector=='even':return .5*(a+a[:,(-ind)%(4*N)])
  if sector=='odd-even':
   b=a-np.roll(a,2*N,axis=1)
   return .25*(b+b[:,(-ind)%(4*N)])
  raise ValueError(sector)
 # Kernel K_d with d in Z is even, so the reflected-extension trick gives Toeplitz + Hankel.
 nfft=4*M
 kernels=np.zeros((nfft,*H.shape),dtype=np.complex128)
 kernels[0]=KF[0]
 kernels[1:L]=KF[1:L]
 kernels[-(L-1):]=KF[1:L][::-1]
 KF2=fft(kernels,axis=0,workers=-1)
 del kernels
 active=np.array([1 if (2*n+1)*math.pi*KT < cutoff else 0 for n in range(M)])
 coulomb_vector=active[:,None,None,None]*g
 def matvec(x):
  a=proj(x).reshape((M,*H.shape));a=g*a
  v=fftn(a,axes=(-3,-2,-1))
  ext=np.zeros((nfft,*H.shape),dtype=np.complex128)
  ext[:M]=v[::-1]
  ext[M:2*M]=v
  Y=ifft(fft(ext,axis=0,workers=-1)*KF2,axis=0,workers=-1)[M:2*M]
  out=ifftn(Y,axes=(-3,-2,-1)).real/Nq
  y=g*out
  if mu_star:
   factor=(2*mu_star/Nq)*np.sum(coulomb_vector*proj(x))
   y-=factor*coulomb_vector
  return proj(y).ravel()
 op=LinearOperator((M*Nq,M*Nq),matvec=matvec,dtype=np.float64)
 v0=np.zeros((M,*H.shape),float)
 v0[0]=np.sqrt(w*Z[0])*(np.cos(qx)[:,None,None] if sector=='odd-even' else np.ones(H.shape))
 v0=proj(v0).ravel();v0/=np.linalg.norm(v0)
 eig,ev=eigsh(op,k=1,v0=v0,tol=tol,which='LA',maxiter=150)
 evalv=float(eig[0]);res=float(np.linalg.norm(matvec(ev[:,0])-evalv*ev[:,0]))
 data=dict(sector=sector,mu_star=mu_star,N=N,M=M,nt=nt,eigenvalue=evalv,ritz_residual=res,Z0_min=float(Z[0].min()),Z0_max=float(Z[0].max()),seconds=time.perf_counter()-t0,nu1_eV=nu1)
 if include_bound:
  # finite spatial spectral norm: Perron eigenvalue of sqrt(w) (lambda H*) sqrt(w).
  Vhat=fftn(lam*H);sqrw=np.sqrt(w)
  def smul(x):return (sqrw*ifftn(fftn(sqrw*x.reshape(H.shape))*Vhat).real/Nq).ravel()
  Sop=LinearOperator((Nq,Nq),matvec=smul,dtype=np.float64)
  s_eval,svec=eigsh(Sop,k=1,which='LA',tol=1e-10,maxiter=100)
  data['spatial_positive_operator_norm']=float(s_eval[0]);data['spatial_ritz_residual']=float(np.linalg.norm(smul(svec[:,0])-s_eval[0]*svec[:,0]))
  data['max_w']=float(w.max())
  # bounding all n,m by ||S|| a_{|n-m|}+a_{n+m+1} over sqrt((2n+1)(2m+1)).
  # exact infinite tail bounds on the frequency-only scalar matrix using zeta tails;
  # tail sum of a_l <= r^2/(L-1) for L>=2 using integral test.
  r=Om/nu1
  def a(j):return r*r/(j*j+r*r)
  A=math.pi*r/math.tanh(math.pi*r)
  # all n>=M: sum_{m>=M} a_|n-m| <= A; Hankel <= sum_{l>=2M+1} a_l <= r^2/(2M)
  tail_bound=float(s_eval[0])*(A+r*r/(2*M))/(2*M+1)
  # Hilbert-Schmidt bound for cross-frequency scalar matrix;
  # direct sum for m upto M+Lcut, remaining using 1/m^4 conservative.
  n=np.arange(M,dtype=float)
  m=np.arange(M,M+max(2000,20*M),dtype=float)
  d=np.abs(n[:,None]-m[None,:]);h=n[:,None]+m[None,:]+1
  cm=(a(d)+a(h))/np.sqrt((2*n[:,None]+1)*(2*m[None,:]+1))
  bound_cross=float(s_eval[0])*math.sqrt(np.sum(cm*cm))
  # residual m>=mcap: with m>=2M, |n-m|>=m/2, so a_d+a_h<= 2*(4r^2/m^2)
  # squared / [(2n+1)(2m+1)] <= (8r^2)^2/(2m^5) * sum_{n<M}1/(2n+1)
  mcap=int(m[-1]+1);tail_cross_extra=(s_eval[0]**2)*(64*r**4)/2*(np.sum(1/(2*n+1)))*(1/(4*(mcap-1)**4))
  bound_cross=math.sqrt(bound_cross**2+tail_cross_extra)
  data.update(tail_upper=tail_bound,cross_upper=bound_cross,cond_margin=(1-evalv)*(1-tail_bound)-bound_cross**2,
              bound_scope='upper only if spatial norm itself certified; eigenvalue is numerical Ritz; finite electronic momentum grid, not continuum; positive norm bounds exact algebra')
 return data
if __name__=='__main__':
 rows=[]
 for n,m in [(16,6),(24,6),(24,8),(24,16),(24,32),(24,64),(32,16)]:
  a=calc(n,m);rows.append(a);print(json.dumps(a),flush=True)
  (R/'r10_frequency_convergence.json').write_text(json.dumps(rows,indent=2))
