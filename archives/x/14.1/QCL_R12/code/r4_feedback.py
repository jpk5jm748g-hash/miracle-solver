"""Stimulated secular Poisson feedback with re-evaluated all inter/intraperiod LO/roughness edges.
Single resonant optical pair, uniform maximum-T surrogate; no full many-body NEGF.
"""
import json,itertools,math
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_laguerre,i0e
from scipy.constants import e,hbar,h,c,m_e,epsilon_0,k as kB
import r3
from r3 import CFG,eigen,make_edges,steady,D
from r4_thermal_design import guide

# Fix R3's finite roughness interface enumeration to cover every interface in a 9-period window.
def rough_full(cfg,z,f,dz,g,T,nq):
    L=sum(cfg['th']);bd0=np.r_[0,np.cumsum(cfg['th'])[:-1]]-L/2;jlo=math.floor(z[0]/L)-2;jhi=math.ceil(z[-1]/L)+2
    bd=np.concatenate([bd0+j*L for j in range(jlo,jhi+1)]);bd=bd[(bd>z[0])&(bd<z[-1])];amp=np.sum((np.interp(bd,z,f)/(dz*1e-9))**2);mass=cfg['mw']*m_e;lc=8e-9;delta=.15e-9;kb=kB*T/e;x,w=roots_laguerre(nq);ei=kb*x;ef=ei+g;ki=np.sqrt(2*mass*e*ei)/hbar;kf=np.sqrt(2*mass*e*ef)/hbar;arg=ki*kf*lc**2/2
    return mass/hbar**3*(cfg['off']*e)**2*amp*np.pi*delta**2*lc**2*np.dot(w,np.exp(-((ki-kf)*lc)**2/4)*i0e(arg))*1e-12
r3.rough=rough_full

def run(T,N,w,l,alpha,dx=.05,nq=24):
    cfg=CFG['THz'];L=sum(cfg['th']);n=round(L/dx);dz=L/n;M=9;mid=M//2;phi=np.zeros(n);q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2;ns=cfg['ns'];t=N*L*1e-9;A=w*l;vp=cfg['field']*L
    for it in range(80):
        B=eigen(cfg,n,M,phi);z,V,E,v,ids,ds,qual,err,dz=B;edges=make_edges(cfg,B,T,nq);p0,j0,h0,en0,r0,out,Q=steady(edges,len(ids));nr=cfg['nr'];pairs=[]
        for a,b in itertools.product(range(len(ids)),repeat=2):
            g=E[ids[a]]-E[ids[b]]
            if g<=0:continue
            dip=abs(np.dot(v[:,ids[a]]*z,v[:,ids[b]]));gam=hbar/e*1e12*((out[a]+out[b])/2+.2);sigma=(g*e/hbar)*(e*dip*1e-9)**2/(nr*epsilon_0*c*gam*e);pairs.append((a,b,g,dip,gam,sigma))
        a,b,g,dip,gam,sigma=max([x for x in pairs if cfg['target'][0]<x[2]<cfg['target'][1]],key=lambda x:x[3]);coef=sigma*ns/(L*1e-9)/100;g0=coef*(p0[a]-p0[b]);ai=float(guide(w,t,g*e/h));loss=ai+alpha;s=0.
        if g0>loss:
            p1,*_=steady(edges,len(ids),(a,b,1.));kap=(p0[a]-p0[b])/(p1[a]-p1[b])-1;assert kap>0;s=(g0/loss-1)/kap
        p,j,heat,ent,res,_,_=steady(edges,len(ids),(a,b,s));phot=s*(p[a]-p[b]);don=(np.searchsorted(np.cumsum(cfg['th']),(z[mid*n:(mid+1)*n]+L/2)%L)%2==1).astype(float);don/=don.sum();ne=((v[:,ids]**2)@p).reshape(M,n).sum(0);charge=e*ns*(don-ne)/(dz*1e-9);ff=np.fft.fft(charge);ff[0]=0;ff[1:]/=epsilon_0*cfg['es']*sym[1:];new=np.fft.ifft(ff).real;defect=float(max(abs(new-phi)))
        if defect<2e-8:break
        phi=.5*phi+.5*new
    J=e*ns*j*1e12;Pin=J*A*(N*vp+.5+4.5e-8*J);P=N*e*ns*A*1e12*g*phot*alpha/loss;f=np.linspace(*cfg['target'],401);spectrum=np.zeros_like(f)
    for aa,bb,gg,dd,ww,ss in pairs:spectrum+=ss*ns/(L*1e-9)/100*(p[aa]-p[bb])*f/gg*ww*ww/((f-gg)**2+ww*ww)
    rr=dict(T=T,dx_nm=dz,nq=nq,N=N,width_um=w*1e6,length_mm=l*1e3,alpha=alpha,iterations=it+1,poisson_defect_V=defect,stationary_defect_ps=res,energy_defect_eV_ps=abs(vp*j-heat-g*phot),photon_eV=g,frequency_THz=g*e/h/1e12,dip_nm=dip,linewidth_meV=gam*1000,match_min=float(min(qual)),match_rms_meV=float(np.sqrt(np.mean(err**2))*1000),inversion_dark=p0[a]-p0[b],inversion_stimulated=p[a]-p[b],gain_dark_cm=g0,gain_clamped_cm=coef*(p[a]-p[b]),loss_cm=loss,s_ps=s,J_kAcm2=J/1e7,Pout_W=P,Pin_W=Pin,heat_W=Pin-P,WPE=P/Pin,max_saturated_total_gain_cm=float(max(spectrum)),saturated_total_gain_at_pair_cm=float(np.interp(g,f,spectrum)),pair=[a,b],states=len(ids),p=p.tolist(),dark_at_same_phi=p0.tolist(),phi_pp_V=float(np.ptp(phi)))
    assert defect<2e-8 and res<1e-10 and rr['energy_defect_eV_ps']<1e-10 and Pin>=P>=0 and min(p)>=0
    return rr

if __name__=='__main__':
    N=180;w=100e-6;l=.25e-3;alpha=27.6;A=w*l;t=N*sum(CFG['THz']['th'])*1e-9;records=[]
    for k,rb in [(6.,1e-8),(3.,1e-7)]:
        R=(t/(8*k)+rb/2)/A
        for dx,nq in [(.05,24),(.025,32)]:
            evaluations={}
            def func(T):
                if T not in evaluations:evaluations[T]=run(T,N,w,l,alpha,dx,nq)
                return T-77-R*evaluations[T]['heat_W']
            try:
                T=brentq(func,77,300,xtol=1e-6);F=func(T);r=evaluations[T];slope=(func(T+.1)-func(T-.1))/.2;records.append(dict(k=k,rb=rb,R_KW=R,heat_defect_K=F,local_residual_slope=slope,root=r,evals=len(evaluations)))
            except Exception as ex:records.append(dict(k=k,rb=rb,dx=dx,error=str(ex),evals=len(evaluations)))
            (D/'r4_feedback.json').write_text(json.dumps(records,indent=2));print(records[-1],flush=True)
