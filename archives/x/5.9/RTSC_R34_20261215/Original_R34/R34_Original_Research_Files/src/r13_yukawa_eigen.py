#!/usr/bin/env python3
"""R13: full screened Einstein-phonon vs lattice-Yukawa Coulomb FFT block.
Uses R09/R10 noninteracting Lindhard normal-state screening and R10 normal Z,
without claiming a selfconsistent superconducting conserving vertex. The
Coulomb comparison is an exact operator ordering; printed eigenvalues are
finite-mesh iterative floating-point diagnostics.
"""
import json, math, time, sys
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.fft import fftn, ifftn, fft, ifft
from scipy.sparse.linalg import LinearOperator,eigsh
from numpy.polynomial.legendre import leggauss
from r10_infinite_frequency import theta
ROOT=Path(__file__).resolve().parent.parent
REF=json.loads((ROOT/'results/r09_static_screen.json').read_text())
KT=8.617333262145e-5*300.; nu1=2*math.pi*KT; beta=1/KT
OM=.112; LAM=5.2; NF=REF['NF_eV_inverse']; mu=REF['mu_eV']; hop=.8; NB=3

def prepare(N,M,nt=128):
    t0=time.perf_counter();k=2*np.pi*np.arange(N)/N
    eps=-2*hop*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])-mu
    f=expit(-beta*eps);w=f*(1-f)/KT;w/=w.mean()
    LL=2*M;chi=np.zeros((LL,N,N,N),float)
    nodes, ww=leggauss(nt);tau=(nodes+1)*beta/4;wt=ww*beta/4
    ar=np.arange(LL)
    for ti,wi in zip(tau,wt):
        A=expit(-beta*eps)*np.exp(ti*eps)
        B=expit(beta*eps)*np.exp(-ti*eps)
        C=ifftn(np.conj(fftn(A))*fftn(B)).real/N**3
        chi+=4*NB*wi*np.cos(2*np.pi*ar*ti/beta)[:,None,None,None]*C[None]
    qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
    H=theta(qx,.4)[:,None,None]*theta(qy,2.6)[None,:,None]*theta(qy,2.6)[None,None,:]
    delta=np.maximum(0,np.tile(chi[0],(4,1,1))[None]-np.tile(chi,(1,4,1,1)))
    freq=np.arange(LL)[:,None,None,None]
    KK=LAM*H[None]*OM**2/(OM**2+(nu1*freq)**2+OM**2*LAM*H[None]*delta/NF)
    KF=fftn(KK,axes=(-3,-2,-1)); w=np.tile(w,(4,1,1)); Q=w.size
    convw=ifftn(KF[:M]*fftn(w)[None],axes=(-3,-2,-1)).real/Q
    Z=np.array([1+(convw[0]+2*np.sum(convw[1:n+1],axis=0))/(2*n+1) for n in range(M)])
    g=np.sqrt(w[None]/((2*np.arange(M)[:,None,None,None]+1)*Z))
    nfft=4*M
    kk=np.zeros((nfft,*H.shape),dtype=np.complex128)
    kk[0]=KF[0];kk[1:LL]=KF[1:LL];kk[-(LL-1):]=KF[1:LL][::-1]
    KF2=fft(kk,axis=0,workers=2)
    active=np.array([1 if (2*n+1)*math.pi*KT<.8 else 0 for n in range(M)])
    v0=np.broadcast_to(np.cos(qx)[:,None,None],H.shape).copy()
    return dict(N=N,M=M,shape=H.shape,Q=Q,g=g,active=active,KF2=KF2,v0=v0,Z=Z,tsetup=time.perf_counter()-t0)

def run(dat,kind='contact',kappa=1.0,mu0=.12,sector='even',tol=2e-7):
    t0=time.perf_counter();N=dat['N'];M=dat['M'];shape=dat['shape'];Q=dat['Q'];g=dat['g'];active=dat['active'];KF2=dat['KF2'];ind=np.arange(4*N)
    W=None
    if kind=='yukawa':
        qx=2*np.pi*np.arange(4*N)/(4*N);qy=2*np.pi*np.arange(N)/N
        s=4*np.sin(qx/2)**2;sy=4*np.sin(qy/2)**2
        W=1/(kappa*kappa+s[:,None,None]+sy[None,:,None]+sy[None,None,:])
        W=mu0*W/W.mean()
        Wfft=fftn(W)
    def project(a):
        if sector=='even':return .5*(a+a[:,(-ind)%(4*N)])
        if sector=='odd-even':
            b=a-np.roll(a,2*N,axis=1)
            return .25*(b+b[:,(-ind)%(4*N)])
        if sector=='full':return a
        raise ValueError(sector)
    def matvec(x):
        a=project(x.reshape((M,*shape)))
        v=fftn(g*a,axes=(-3,-2,-1))
        ext=np.zeros((4*M,*shape),np.complex128)
        ext[:M]=v[::-1];ext[M:2*M]=v
        conv=ifft(fft(ext,axis=0,workers=2)*KF2,axis=0,workers=2)[M:2*M]
        y=g*(ifftn(conv,axes=(-3,-2,-1)).real/Q)
        if mu0:
            src=np.sum(active[:,None,None,None]*g*a,axis=0)
            if kind=='contact':
                coul=mu0*src.mean()
            elif kind=='yukawa':
                coul=ifftn(Wfft*fftn(src)).real/Q
            else:raise ValueError(kind)
            y-=2*active[:,None,None,None]*g*coul
        return project(y).ravel()
    dim=M*Q
    op=LinearOperator((dim,dim),matvec=matvec,dtype=np.float64)
    start=np.zeros((M,*shape))
    start[0]=g[0]*(np.cos(2*np.pi*np.arange(4*N)/(4*N))[:,None,None] if sector=='odd-even' else 1.)
    start=project(start).ravel();start/=np.linalg.norm(start)
    vals,vecs=eigsh(op,k=1,which='LA',v0=start,tol=tol,maxiter=120)
    y=vecs[:,0];lam=float(vals[0]);res=float(np.linalg.norm(matvec(y)-lam*y))
    return dict(N=N,M=M,nt=128,sector=sector,kind=kind,kappa=(kappa if kind=='yukawa' else None),mu_star_uniform=mu0,
                eigenvalue=lam,ritz_residual=res,elapsed_s=time.perf_counter()-t0, setup_elapsed_s=dat['tsetup'])

if __name__=='__main__':
    rows=[]
    configs=[(16,6,['even','odd-even']),(24,6,['even','odd-even']),(32,6,['even']),(48,6,['even'])]
    if '--small' in sys.argv:configs=configs[:1]
    for N,M,sectors in configs:
        d=prepare(N,M)
        for sec in sectors:
            for kind,kappa in [('contact',1.),('yukawa',1.),('yukawa',4.)]:
                ans=run(d,kind,kappa,sector=sec)
                rows.append(ans); print(json.dumps(ans),flush=True)
                (ROOT/'results/r13_yukawa_eigen.json').write_text(json.dumps({'scope':'FINITE lattice momentum and six-frequency screened phonon calculation. No selfconsistent anomalous electron bubble, conserving vertex, or continuum certification.','rows':rows},indent=2))
