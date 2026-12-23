"""Projected two-period NEGF: all four THz subbands in each of two periods.
Microscopic discrete longitudinal Froehlich modes and area-averaged Gaussian roughness.
Finite transverse zero-momentum projection, illustrative reservoirs; no full stack/continuum claim.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,math,numpy as np
from scipy.constants import e,h,k as kB,epsilon_0
from scipy.signal import hilbert
from scipy.special import expit
from r3 import CFG,eigen,D
from r3_negf import shift,herm

def superop(M):
    m=M.shape[-1]
    return np.einsum('aij,akl->ikjl',M,M.conj(),optimize=True).reshape(m*m,m*m)
def run(nq,div,span=.54):
    cfg=CFG['THz'];L=sum(cfg['th']);M=9;n=round(L/.05);dz=L/n*1e-9;T=150.;ns=cfg['ns'];z,V,E,v,ids,ds,qual,err,_=eigen(cfg,n,M,np.zeros(n));ix=np.r_[ids,ds];assert len(set(ix))==len(ix);w=v[:,ix];m=len(ix);H0=np.diag(E[ix]-min(E[ix]));length=M*L*1e-9;A=(100e-9)**2;vol=A*length;elo=cfg['elo'];nb=1/np.expm1(elo*e/(kB*T));phon=[]
    for k in list(range(-nq,0))+list(range(1,nq+1)):
        q=2*np.pi*k/length;coef=np.sqrt(e*e*(elo*e)/(2*epsilon_0*vol*q*q)*(1/cfg['ei']-1/cfg['es']))/e;phon.append(coef*(w.T@(np.exp(1j*q*z*1e-9)[:,None]*w)))
    rough=[];bd0=np.r_[0,np.cumsum(cfg['th'])[:-1]]-L/2;bd=np.concatenate([bd0+j*L for j in range(-M,M+1)]);bd=bd[(bd>z[0])&(bd<z[-1])];rms=.15e-9*np.sqrt(2*np.pi*(8e-9)**2/A)
    for x in bd:
        u=np.array([np.interp(x,z,w[:,j]) for j in range(m)]);rough.append(cfg['off']*rms/dz*np.outer(u,u))
    S=superop(np.array(phon));U=superop(np.array(rough));apply=lambda S,x:(x.reshape(len(x),m*m)@S.T).reshape(x.shape)
    # repeated-space Hartree folded to one period, with background donor density
    prod=np.einsum('mzi,mzj->zij',w.reshape(M,n,m),w.reshape(M,n,m));don=np.ones(n)/n*2 # two periods; normalized mean charge removed in periodic Poisson
    q=2*np.pi*np.fft.fftfreq(n,dz);lap=4*np.sin(q*dz/2)**2/dz**2;gl=np.diag([.008]*(m//2)+[.0005]*(m//2));gr=np.diag([.0005]*(m//2)+[.008]*(m//2));muL=float(max(H0.diagonal())+.015);muR=.005;dE=elo/div;K=round(span/dE);en=np.arange(-K,K+1)*dE;eye=np.eye(m);fL=expit((muL-en)*e/(kB*T));fR=expit((muR-en)*e/(kB*T));lin=fL[:,None,None]*gl;rin=fR[:,None,None]*gr;lout=(1-fL)[:,None,None]*gl;rout=(1-fR)[:,None,None]*gr;sn=np.zeros((len(en),m,m),complex);sp=sn.copy();phi=np.zeros(n)
    for it in range(450):
        gam=herm(sn+sp);pad=2*len(en);re=hilbert(np.pad(gam.real,((pad,pad),(0,0),(0,0))),axis=0).imag[pad:-pad]/2+1j*hilbert(np.pad(gam.imag,((pad,pad),(0,0),(0,0))),axis=0).imag[pad:-pad]/2;H=H0-np.einsum('z,zij->ij',phi,prod);G=np.linalg.inv(en[:,None,None]*eye-H-re+1j*(gl+gr+gam)/2);Ga=G.conj().swapaxes(-1,-2);gn=herm(G@(lin+rin+sn)@Ga);gp=herm(G@(lout+rout+sp)@Ga);pn=herm(apply(S,(nb+1)*shift(gn,div)+nb*shift(gn,-div)));pp=herm(apply(S,(nb+1)*shift(gp,-div)+nb*shift(gp,div)));rn=herm(apply(U,gn));rp=herm(apply(U,gp));nn=pn+rn;np_=pp+rp;rho=herm(dE*np.sum(gn,axis=0)/(2*np.pi));dens=np.einsum('ij,zji->z',rho,prod).real;charge=e*ns*(don-dens)/dz;F=np.fft.fft(charge);F[0]=0;F[1:]/=epsilon_0*cfg['es']*lap[1:];new=np.fft.ifft(F).real;res=max(float(np.max(abs(nn-sn))),float(np.max(abs(np_-sp))),float(np.max(abs(new-phi))))
        if res<5e-10:break
        sn=.7*sn+.3*nn;sp=.7*sp+.3*np_;phi=.7*phi+.3*new
    def flux(a,b):return np.trace(a@gp-b@gn,axis1=1,axis2=2).real
    F0=flux(lin,lout);F1=flux(rin,rout);F2=flux(pn,pp);F3=flux(rn,rp);fac=e*e/h*dE;out=dict(orbitals=m,q_modes=2*nq,rough_interfaces=len(rough),grid_points=len(en),energy_step_eV=dE,iterations=it+1,converged=res<5e-10,residual=res,phonon_matrix_max_eV=float(np.max(np.abs(phon))),rough_matrix_max_eV=float(np.max(np.abs(rough))),I_L_A=float(fac*F0.sum()),I_R_A=float(fac*F1.sum()),I_ph_A=float(fac*F2.sum()),I_rough_A=float(fac*F3.sum()),I_balance_A=float(fac*(F0+F1).sum()),energy_balance_W=float(fac*np.dot(en,F0+F1+F2+F3)),elastic_energy_W=float(fac*np.dot(en,F3)),spectral_identity=float(np.max(abs(1j*(G-Ga)-gn-gp))),rho_eig=np.linalg.eigvalsh(rho).tolist(),phi_pp_V=float(np.ptp(phi)),match_min=float(min(qual)),occupation=rho.diagonal().real.tolist(),neutralizing_background_mean_Cm3=float(np.mean(charge)),mu_L_eV=muL,mu_R_eV=muR)
    return out
if __name__=='__main__':
    out=[]
    for nq,div in [(16,8),(32,16)]:
        try:a=run(nq,div)
        except Exception as exc:a=dict(q_modes=2*nq,error=repr(exc))
        out.append(a);(D/'r5_negf.json').write_text(json.dumps(out,indent=2));print(a,flush=True)
