"""Energy-resolved Pauli kinetic model on rounded energy-shift grids.
Physical bulk LO and Gaussian roughness form factors in isotropic in-plane parabolic band.
No momentum-direction correlations, coherent off-diagonal NEGF, or e-e calibration.
"""
import json,math,itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
from scipy.special import i0e
from scipy.integrate import trapezoid
from scipy.constants import e,hbar,m_e,epsilon_0,k as kB
from r3 import CFG,eigen,D

def edge_rates(cfg,z,v,ids,ds,E,dz,dE,span,T):
    m=len(ids);L=sum(cfg['th']);elo=cfg['elo'];vp=cfg['field']*L;nv=round(vp/dE);nl=round(elo/dE);assert math.gcd(nv,nl)==1
    Emin=math.floor(min(E[ids])/dE)*dE;ng=math.ceil((max(E[ids])-Emin+span)/dE)+1;grid=Emin+dE*np.arange(ng);K=grid[None,:]-E[ids,None];valid=K>=0;idx=np.full((m,ng),-1);idx[valid]=np.arange(valid.sum());mass=cfg['mw']*m_e;kk=np.sqrt(2*mass*e*np.maximum(K,0))/hbar;nb=1/np.expm1(elo*e/(kB*T));pref=mass*(e*e*elo*e/(2*epsilon_0)*(1/cfg['ei']-1/cfg['es']))/(2*np.pi*hbar**3)*1e-12
    bd0=np.r_[0,np.cumsum(cfg['th'])[:-1]]-L/2;bd=np.concatenate([bd0+j*L for j in range(math.floor(z[0]/L)-2,math.ceil(z[-1]/L)+3)]);bd=bd[(bd>z[0])&(bd<z[-1])];lc=8e-9;delta=.15e-9;pref_ir=mass/hbar**3*(cfg['off']*e)**2*np.pi*delta**2*lc**2*1e-12
    nn=2**int(np.ceil(np.log2(len(z)*4)));q=2*np.pi*np.fft.rfftfreq(nn,dz*1e-9);out=[]
    for a,b,d in [(a,b,0) for a in range(m) for b in range(a+1)]+[(a,b,1) for a in range(m) for b in range(m)]:
        f=v[:,ids[a]]*v[:,(ids if d==0 else ds)[b]];ff=abs(np.fft.rfft(f,nn))**2;amp=np.sum((np.interp(bd,z,f)/(dz*1e-9))**2)
        for sg in (-1,0,1):
            if a==b and d==0 and sg!=1:continue # identical subband: emission and its reverse only
            j=np.arange(ng);j2=j+d*nv-sg*nl;ok=(j2>=0)&(j2<ng)&valid[a];j=j[ok];j2=j2[ok];ok=valid[b,j2];j=j[ok];j2=j2[ok];i1=idx[a,j];i2=idx[b,j2]
            if not len(j):continue
            ki=kk[a,j];kf=kk[b,j2]
            if sg==0:
                arg=ki*kf*lc**2/2;rate=pref_ir*amp*np.exp(-((ki-kf)*lc)**2/4)*i0e(arg);fw=rate;bw=rate
            else:
                rr=[]
                for i in range(0,len(j),48):
                    a1=ki[i:i+48,None];b1=kf[i:i+48,None];den=np.sqrt((q[None,:]**2+(a1-b1)**2)*(q[None,:]**2+(a1+b1)**2));rr.extend(pref*2*trapezoid(ff[None,:]/np.maximum(den,1e-100),q,axis=1))
                rr=np.array(rr);fw=rr*(nb+(sg==1));bw=rr*(nb+(sg==-1))
            out.append(np.stack([i1,i2,fw,bw,np.full(len(j),d),np.full(len(j),sg)],axis=1))
    ed=np.concatenate(out);ed=ed[(ed[:,0]!=ed[:,1])&(ed[:,2]+ed[:,3]>0)];return idx,grid,K,ed,valid,nv,nl

def solve_block(ed,n,fill,p=None):
    a,b=ed[:,:2].astype(int).T;w,v=ed[:,2:4].T;graph=coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n));components=connected_components(graph,directed=False,return_labels=False);assert components==1,components
    if p is None:p=np.ones(n)/n
    for it in range(500):
        f=fill*p;assert min(f)>=-1e-12 and max(f)<1;fw=w*(1-f[b]);bw=v*(1-f[a]);Q=coo_matrix((np.r_[fw,bw,-fw,-bw],(np.r_[b,a,a,b],np.r_[a,b,a,b])),shape=(n,n)).tolil();Q[-1,:]=np.ones(n);rhs=np.zeros(n);rhs[-1]=1;pn=spsolve(Q.tocsc(),rhs);assert min(pn)>-1e-12;pn=np.maximum(pn,0);pn/=pn.sum();err=max(abs(pn-p));
        if err<2e-13:break
        damp=min(.6,.95/max(1,fill*max(pn)));p=(1-damp)*p+damp*pn
    f=fill*p;flux=w*p[a]*(1-f[b])-v*p[b]*(1-f[a]);res=np.zeros(n);np.add.at(res,a,-flux);np.add.at(res,b,flux);j=np.dot(ed[:,4],flux);phon=np.dot(ed[:,5],flux);return p,f,float(j),float(phon),float(max(abs(res))),it+1

def run(T,dE,span,dx=.05):
    cfg=CFG['THz'];L=sum(cfg['th']);n=round(L/dx);M=9;dz=L/n;phi=np.zeros(n);ns=cfg['ns'];mass=cfg['mw']*m_e;nbin=mass/(np.pi*hbar*hbar)*e*dE;fill=ns/nbin;mid=M//2;q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2
    for it in range(40):
        z,V,E,v,ids,ds,qual,err,dz=eigen(cfg,n,M,phi);idx,grid,K,ed,valid,nv,nl=edge_rates(cfg,z,v,ids,ds,E,dz,dE,span,T);p,f,j,phon,res,nit=solve_block(ed,int(valid.sum()),fill);p2=np.zeros_like(K);p2[valid]=p;pop=p2.sum(1);don=(np.searchsorted(np.cumsum(cfg['th']),(z[mid*n:(mid+1)*n]+L/2)%L)%2==1).astype(float);don/=don.sum();ne=((v[:,ids]**2)@pop).reshape(M,n).sum(0);charge=e*ns*(don-ne)/(dz*1e-9);ff=np.fft.fft(charge);ff[0]=0;ff[1:]/=epsilon_0*cfg['es']*sym[1:];new=np.fft.ifft(ff).real;errphi=float(max(abs(new-phi)))
        if errphi<1e-7:break
        phi=.35*phi+.65*new
    lo,hi=cfg['target'];pair=max((abs(np.dot(v[:,ids[a]]*z,v[:,ids[b]])),a,b) for a,b in itertools.product(range(len(ids)),repeat=2) if lo<E[ids[a]]-E[ids[b]]<hi);dip,a,b=pair;energy_err=abs(nv*dE*j-nl*dE*phon);ke=float(np.sum(np.maximum(K,0)*p2));tail=float(np.sum(p2[:,grid>grid[-1]-.03]));out=dict(T=T,dE_eV=dE,span_eV=span,nstates=int(valid.sum()),edges=len(ed),nsubbands=len(ids),iterations=it+1,blocking_iterations=nit,phi_defect_V=errphi,stationary_defect_ps=res,energy_defect_eV_ps=energy_err,rounded_bias_eV=nv*dE,bias_error_eV=nv*dE-cfg['field']*L,LO_eV=nl*dE,mean_kinetic_eV=ke,kBT_eV=kB*T/e,tail_probability=tail,populations=pop.tolist(),fmax=float(max(f)),J_kAcm2=e*ns*j*1e12/1e7,phonons_per_ps=phon,chosen_gap_eV=float(E[ids[a]]-E[ids[b]]),chosen_dip_nm=float(dip),chosen_inversion=float(pop[a]-pop[b]),match_min=float(min(qual)),energy_grid_eV=grid.tolist(),subband_energies_eV=E[ids].tolist(),energy_distributions=p2.tolist())
    assert errphi<1e-7 and res<1e-9 and energy_err<1e-9 and min(p)>=0 and max(f)<1
    return out
if __name__=='__main__':
    rows=[]
    for T,dE,span in [(150,.0024,.24),(150,.0009,.24),(150,.0009,.36),(261,.0024,.24),(261,.0009,.24)]:
        try:r=run(T,dE,span)
        except Exception as ex:r=dict(T=T,dE_eV=dE,span_eV=span,error=str(ex))
        rows.append(r);(D/'r4_pauli.json').write_text(json.dumps(rows,indent=2));print({k:v for k,v in r.items() if k not in ['energy_grid_eV','energy_distributions']},flush=True)
