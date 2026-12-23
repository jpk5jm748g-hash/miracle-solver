"""Finite projected SCBA NEGF with optical-phonon shifts, self-consistent Dirichlet Poisson.
Assumed reservoir coupling and effective phonon matrix; no in-plane continuum or full device claim.
"""
import json
import numpy as np
from scipy.constants import e,h,k as kB,epsilon_0
from scipy.special import expit
from scipy.signal import hilbert
from scipy.linalg import solve_banded
from r3 import CFG,eigen,D

def shift(a,m):
    b=np.zeros_like(a)
    if m>0:b[:-m]=a[m:]
    elif m<0:b[-m:]=a[:m]
    else:b=a.copy()
    return b

def herm(x):return (x+x.conj().swapaxes(-1,-2))/2

def run(tag,stepdiv,span):
    cfg=CFG[tag];T=300 if tag=='midIR' else 261;L=sum(cfg['th']);n=round(L/.1);dz=L/n*1e-9
    z,V,E,v,ids,ds,qual,err,_=eigen(cfg,n,7 if tag=='midIR' else 9,np.zeros(n));lo,hi=cfg['target'];pairs=[(abs(np.dot(v[:,a]*z,v[:,b])),a,b) for a in ids for b in ids if lo<E[a]-E[b]<hi];dip,u,l=max(pairs);i=min([a for a in ids if a not in (u,l)],key=lambda a:abs(E[a]-E[u]));ix=[l,u,i];H0=np.diag(E[ix]-E[l]);psi=v[:,ix].reshape(-1,n,3);prod=np.einsum('mzi,mzj->zij',psi,psi);don=np.ones(n)/n;ns=cfg['ns'];N=cfg['elo'];dE=N/stepdiv;K=int(round(span/dE));energy=np.arange(-K,K+1)*dE;I=np.eye(3);gl=np.diag([0.,.002,.012]);gr=np.diag([.012,.002,0.]);muL=float(max(H0.diagonal())+.02);muR=-.02;fL=expit((muL-energy)*e/(kB*T));fR=expit((muR-energy)*e/(kB*T));lin=fL[:,None,None]*gl;rin=fR[:,None,None]*gr;lout=(1-fL)[:,None,None]*gl;rout=(1-fR)[:,None,None]*gr;nb=1/np.expm1(N*e/(kB*T));M=np.array([[.001,.002,.001],[.002,.001,.002],[.001,.002,.001]]) # eV, effective one optical mode; not calibrated
    sp=np.zeros_like(lin,dtype=complex);sn=sp.copy();phi=np.zeros(n);ab=np.zeros((3,n));ab[0,1:]=-1;ab[1]=2;ab[2,:-1]=-1;ab[1,[0,-1]]=3
    def trans(x):return M@x@M
    for it in range(500):
        gam=herm(sn+sp);pad=2*len(energy);real=hilbert(np.pad(gam.real,((pad,pad),(0,0),(0,0))),axis=0).imag[pad:-pad]/2+1j*hilbert(np.pad(gam.imag,((pad,pad),(0,0),(0,0))),axis=0).imag[pad:-pad]/2
        H=H0-np.einsum('z,zij->ij',phi,prod);G=np.linalg.inv(energy[:,None,None]*I-H-real+1j*(gl+gr+gam)/2);Ga=G.conj().swapaxes(-1,-2);gn=herm(G@(lin+rin+sn)@Ga);gp=herm(G@(lout+rout+sp)@Ga)
        nn=herm(trans((nb+1)*shift(gn,stepdiv)+nb*shift(gn,-stepdiv)));pp=herm(trans((nb+1)*shift(gp,-stepdiv)+nb*shift(gp,stepdiv)));rho=herm(dE*np.sum(gn,axis=0)/(2*np.pi));dens=np.einsum('ij,zji->z',rho,prod).real;newphi=solve_banded((1,1),ab,e*ns*(don-dens)*dz/(epsilon_0*cfg['es']));res=max(float(np.max(abs(nn-sn))),float(np.max(abs(pp-sp))),float(np.max(abs(newphi-phi))))
        if res<2e-10:break
        sn=.65*sn+.35*nn;sp=.65*sp+.35*pp;phi=.65*phi+.35*newphi
    def flux(a,b):return np.trace(a@gp-b@gn,axis1=1,axis2=2).real
    Lf=flux(lin,lout);Rf=flux(rin,rout);Pf=flux(nn,pp);factor=e*e/h*dE
    result=dict(tag=tag,T=T,step_eV=dE,span_eV=float(K*dE),points=len(energy),iterations=it+1,residual=res,orbital_energies_eV=H0.diagonal().tolist(),occupations=rho.diagonal().real.tolist(),rho_eig=np.linalg.eigvalsh(rho).tolist(),hole_eig=np.linalg.eigvalsh(herm(dE*np.sum(gp,axis=0)/(2*np.pi))).tolist(),I_L_A=float(factor*Lf.sum()),I_R_A=float(factor*Rf.sum()),I_ph_A=float(factor*Pf.sum()),I_balance_A=float(factor*(Lf+Rf).sum()),E_L_W=float(factor*np.dot(energy,Lf)),E_R_W=float(factor*np.dot(energy,Rf)),E_ph_W=float(factor*np.dot(energy,Pf)),energy_balance_W=float(factor*np.dot(energy,Lf+Rf+Pf)),phi_pp_V=float(np.ptp(phi)),spectral_weight=np.linalg.eigvalsh(herm(dE*np.sum(gn+gp,axis=0)/(2*np.pi))).tolist(),spectral_identity=float(np.max(abs(1j*(G-Ga)-gn-gp))),dip_nm=float(dip),mu_L_eV=muL,mu_R_eV=muR,phonon_matrix_eV=M.tolist())
    assert min(result['rho_eig'])>=-1e-10 and abs(result['I_ph_A'])<1e-14
    return result
if __name__=='__main__':
    rows=[]
    for tag,div,span in [('midIR',16,1.0),('midIR',32,1.2),('THz',16,.7),('THz',32,1.)]:
        out=run(tag,div,span);rows.append(out);(D/'r3_negf.json').write_text(json.dumps(rows,indent=2));print(out,flush=True)
