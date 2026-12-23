"""Finite projected SCBA+screened exchange and two-energy response.
Energy eV; potentials V; density per projected orbital. No full in-plane continuum.
Both signs of longitudinal phonon and screened Coulomb modes are kept.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json, numpy as np
from scipy.constants import e,h,hbar,k as kB,epsilon_0
from scipy.signal import hilbert
from scipy.special import expit
from r3 import CFG,eigen,D
from r3_negf import shift,herm
from r5_negf import superop

class Model:
 def __init__(self,nq=16,div=8,span=.54,T=150.,screen_nm=10.):
    cfg=CFG['THz']; L=sum(cfg['th']); M=9;n=round(L/.05);self.dz=dz=L/n*1e-9;self.ns=cfg['ns'];self.eps=epsilon_0*cfg['es'];self.T=T;self.nq=nq;self.div=div;self.screen=screen_nm
    z,V,E,v,ids,ds,qual,err,_=eigen(cfg,n,M,np.zeros(n));ix=np.r_[ids,ds];w=v[:,ix];m=len(ix);self.m=m;self.n=n;self.H0=np.diag(E[ix]-min(E[ix]));length=M*L*1e-9;A=(100e-9)**2;vol=A*length;elo=cfg['elo'];self.nb=1/np.expm1(elo*e/(kB*T));phon=[];coul=[]
    for k in list(range(-nq,0))+list(range(1,nq+1)):
        q=2*np.pi*k/length;M_q=w.T@(np.exp(1j*q*z*1e-9)[:,None]*w);coef=np.sqrt(e*e*(elo*e)/(2*epsilon_0*vol*q*q)*(1/cfg['ei']-1/cfg['es']))/e;phon.append(coef*M_q)
        vc=e*e/(self.eps*vol*(q*q+(1/(screen_nm*1e-9))**2))/e;coul.append(np.sqrt(vc)*M_q)
    self.S=superop(np.array(phon));self.C=superop(np.array(coul));rough=[];bd0=np.r_[0,np.cumsum(cfg['th'])[:-1]]-L/2;bd=np.concatenate([bd0+j*L for j in range(-M,M+1)]);bd=bd[(bd>z[0])&(bd<z[-1])];rms=.15e-9*np.sqrt(2*np.pi*(8e-9)**2/A)
    for x in bd:
        u=np.array([np.interp(x,z,w[:,j]) for j in range(m)]);rough.append(cfg['off']*rms/dz*np.outer(u,u))
    self.U=superop(np.array(rough)); self.prod=np.einsum('mzi,mzj->zij',w.reshape(M,n,m),w.reshape(M,n,m)); self.don=np.ones(n)/n*2
    q=2*np.pi*np.fft.fftfreq(n,dz);self.lap=4*np.sin(q*dz/2)**2/dz**2;self.gl=np.diag([.008]*(m//2)+[.0005]*(m//2));self.gr=np.diag([.0005]*(m//2)+[.008]*(m//2));self.muL=float(max(self.H0.diagonal())+.015);self.muR=.005
    self.dE=dE=elo/div;K=round(span/dE);self.en=en=np.arange(-K,K+1)*dE; self.eye=np.eye(m); fL=expit((self.muL-en)*e/(kB*T));fR=expit((self.muR-en)*e/(kB*T)); self.lin=fL[:,None,None]*self.gl;self.rin=fR[:,None,None]*self.gr;self.lout=(1-fL)[:,None,None]*self.gl;self.rout=(1-fR)[:,None,None]*self.gr
    # Static perturbation parameter is an energy eV; dipole operator normalized by period length.
    self.B=w.T@((z/L)[:,None]*w);self.pad=2*len(en)
 def app(self,S,x):return (x.reshape(-1,self.m*self.m)@S.T).reshape(x.shape)
 def hilb(self,x):
    def H(y):return hilbert(np.pad(y,((self.pad,self.pad),(0,0),(0,0))),axis=0).imag[self.pad:-self.pad]/2
    return H(x.real)+1j*H(x.imag)
 def poisson(self,rho,base=False):
    dens=np.einsum('ij,zji->z',rho,self.prod);charge=e*self.ns*((self.don if base else 0)-dens)/self.dz;F=np.fft.fft(charge);F[0]=0;F[1:]/=self.eps*self.lap[1:];return np.fft.ifft(F)
 def instantaneous(self,rho,base=False,exchange=1.):
    phi=self.poisson(rho,base);return -np.einsum('z,zij->ij',phi,self.prod)-exchange*self.app(self.C,rho),phi
 def collide(self,gn,gp):
    pn=self.app(self.S,(self.nb+1)*shift(gn,self.div)+self.nb*shift(gn,-self.div));pp=self.app(self.S,(self.nb+1)*shift(gp,-self.div)+self.nb*shift(gp,self.div));return pn+self.app(self.U,gn),pp+self.app(self.U,gp)
 def stat(self,bias=0.,exchange=1.,seed=None,tol=2e-12):
    m=self.m;sn=np.zeros((len(self.en),m,m),complex);sp=sn.copy();Hc=np.zeros((m,m),complex)
    if seed is not None:sn,sp,Hc=[x.copy() for x in seed]
    for it in range(600):
        gam=sn+sp;re=self.hilb(gam);G=np.linalg.inv(self.en[:,None,None]*self.eye-self.H0-bias*self.B-Hc-re+1j*(self.gl+self.gr+gam)/2);Ga=G.conj().swapaxes(-1,-2);gn=herm(G@(self.lin+self.rin+sn)@Ga);gp=herm(G@(self.lout+self.rout+sp)@Ga);nn,np_=map(herm,self.collide(gn,gp));rho=herm(self.dE*gn.sum(0)/(2*np.pi));hc,phi=self.instantaneous(rho,True,exchange);hc=herm(hc);res=max(np.max(abs(nn-sn)),np.max(abs(np_-sp)),np.max(abs(hc-Hc)))
        if res<tol:break
        sn=.7*sn+.3*nn;sp=.7*sp+.3*np_;Hc=.7*Hc+.3*hc
    fac=e*e/h*self.dE
    flux=lambda a,b:np.trace(a@gp-b@gn,axis1=1,axis2=2).real
    IL=fac*flux(self.lin,self.lout).sum();IR=fac*flux(self.rin,self.rout).sum();col=flux(nn,np_)
    if res>=tol:raise RuntimeError(('stationary',float(res)))
    return dict(G=G,Ga=Ga,gn=gn,gp=gp,rho=rho,seed=(sn,sp,Hc),iterations=it+1,defect=float(res),I_L_A=float(IL),I_R_A=float(IR),I_balance_A=float(IL+IR),I_collision_A=float(fac*col.sum()),energy_defect_W=float(fac*np.dot(self.en,flux(self.lin,self.lout)+flux(self.rin,self.rout)+col)),spectral_defect=float(np.max(abs(1j*(G-Ga)-gn-gp))),exchange_norm_eV=float(np.linalg.norm(self.app(self.C,rho),2)),rho_min=float(np.linalg.eigvalsh(rho)[0]),phi_pp_V=float(np.ptp(phi.real)))
 def response(self,st,omega_shift,vertex=True,exchange=1.,tol=2e-10):
    # E+ = E+s*dE and E- = E. Off-diagonal +/- Fourier blocks related by adjoint,
    # NOT Hermitian individually. Hilbert along mean energy at fixed frequency.
    s=omega_shift; N=len(self.en);mask=np.arange(N)+s<N;G=st['G'];Ga=st['Ga'];gn=st['gn'];gp=st['gp'];plus=lambda x:shift(x,s);G1=plus(G);Ga1=plus(Ga);gn1=plus(gn);gp1=plus(gp)
    # shift from r3_negf defined to yield x[E+s] on the original grid; checked in __main__.
    dn=np.zeros_like(gn);dp=dn.copy();hc=np.zeros_like(self.B,dtype=complex)
    for it in range(900):
        dgam=dn+dp;dreal=self.hilb(dgam);VR=self.B+hc+dreal-.5j*dgam;VA=self.B+hc+dreal+.5j*dgam
        dgn=G1@VR@gn+gn1@VA@Ga+G1@dn@Ga;dgp=G1@VR@gp+gp1@VA@Ga+G1@dp@Ga;dgn[~mask]=0;dgp[~mask]=0
        rho=self.dE*dgn.sum(0)/(2*np.pi)
        if not vertex:res=0.;break
        nn,np_=self.collide(dgn,dgp);nn[~mask]=0;np_[~mask]=0;hh,_=self.instantaneous(rho,False,exchange);res=max(np.max(abs(nn-dn)),np.max(abs(np_-dp)),np.max(abs(hh-hc)))
        if res<tol:break
        dn=.65*dn+.35*nn;dp=.65*dp+.35*np_;hc=.65*hc+.35*hh
    # Linearized spectral identity for retarded and advanced blocks.
    dgr=G1@VR@G;dga=Ga1@VA@Ga;dgr[~mask]=0;dga[~mask]=0
    dI=e*e/h*self.dE*np.trace(self.lin@dgp-self.lout@dgn,axis1=1,axis2=2).sum() if s==0 else None
    # Differentiated left-minus-right Dyson/Keldysh identity, not a gauge Ward test.
    R0=self.hilb(st['seed'][0]+st['seed'][1])-.5j*(self.gl+self.gr+st['seed'][0]+st['seed'][1]); A0=R0.conj().swapaxes(-1,-2);N0=self.lin+self.rin+st['seed'][0]
    dSR=dreal-.5j*dgam;dSA=dreal+.5j*dgam
    rr=plus(R0)@dgn-dgn@A0+plus(N0)@dga-dgr@N0+dSR@gn-gn1@dSA+dn@Ga-G1@dn+(self.B+hc)@gn-gn1@(self.B+hc)
    rr[~mask]=0
    continuity=float(np.max(abs(np.trace(s*self.dE*dgn-rr,axis1=1,axis2=2))))
    dIR=e*e/h*self.dE*np.trace(self.rin@dgp-self.rout@dgn,axis1=1,axis2=2).sum() if s==0 else None
    chi=np.trace(self.B@rho);out=dict(shift=s,photon_eV=s*self.dE,vertex=vertex,iterations=it+1,defect=float(res),converged=bool(res<tol),chi_per_eV=[float(chi.real),float(chi.imag)],dIL_A_per_eV=None if dI is None else [float(dI.real),float(dI.imag)],spectral_defect_per_eV2=float(np.max(abs(1j*(dgr-dga)-dgn-dgp))),rho_norm_per_eV=float(np.linalg.norm(rho)),linearized_Dyson_trace_defect=float(continuity),dI_balance_A_per_eV=None if dIR is None else float(abs(dIR+dI)))
    return out

def run(nq,div):
    mo=Model(nq,div);st=mo.stat();bare=mo.stat(exchange=0.,seed=st['seed']);resp=[mo.response(st,s,vertex=v) for s in sorted(set([0,div//2,round(.0167/mo.dE),div])) for v in [False,True]];tests=[]
    for delta in [1e-4,3e-5,1e-5]:
        p=mo.stat(delta,seed=st['seed']);m=mo.stat(-delta,seed=st['seed']);ch=np.trace(mo.B@(p['rho']-m['rho']))/(2*delta);di=(p['I_L_A']-m['I_L_A'])/(2*delta);ref=resp[1];tests.append(dict(step_eV=delta,chi_FD=float(ch.real),dI_FD=float(di),chi_relative_error=float(abs(ch-complex(*ref['chi_per_eV']))/abs(ch)),current_relative_error=float(abs(di-complex(*ref['dIL_A_per_eV']))/abs(di))))
    clean=lambda x:{k:v for k,v in x.items() if k not in ['G','Ga','gn','gp','rho','seed']}
    return dict(nq=2*nq,div=div,grid=len(mo.en),dE_eV=mo.dE,stationary=clean(st),without_exchange=clean(bare),response=resp,finite_difference=tests)
if __name__=='__main__':
    assert np.array_equal(shift(np.arange(4),1),[1,2,3,0])
    rows=[]
    for nq,div in [(12,8),(16,16),(24,32)]:
        r=run(nq,div);rows.append(r);(D/'r6_response.json').write_text(json.dumps(rows,indent=2));print(json.dumps(r),flush=True)
