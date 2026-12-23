"""Mid-IR rescreen with doping; converged dark states and actual gain at a fixed optical frequency.
Stimulated single frequency multitransition Poisson, fixed ideal slab confinement/loss.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import copy,json,itertools,numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.constants import e,h,c,hbar,epsilon_0
from scipy.optimize import brentq
from r3 import CFG,solve,eigen,make_edges,steady,D
from r2 import slab
import r4_feedback
base=copy.deepcopy(CFG['midIR'])
def dark(item):
    field,ns,dx=item;c=copy.deepcopy(base);c.update(field=field,ns=ns);CFG['midIR']=c
    try:
        a=solve('midIR',300,dx,9,20);a.update(field_eV_nm=field,ns_m2=ns);return a
    except Exception as exc:return dict(field_eV_nm=field,ns_m2=ns,dx_nm=dx,error=repr(exc))
def stimulated(v):
    cfg=copy.deepcopy(base);cfg.update(field=v['field_eV_nm'],ns=v['ns_m2']);L=sum(cfg['th']);n=round(L/v['dx_nm']);dz=L/n;M=9;mid=M//2;phi=np.zeros(n);q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2;ns=cfg['ns'];N=60;vp=cfg['field']*L;freqs=np.array(v['spectrum_energy_eV']);eg=freqs[np.argmax(v['spectrum_gain_cm'])];sl=slab(h*c/(eg*e),N*L*1e-9,3.2,3.05);G=sl['gain_z_overlap'];ai=sl['alpha_pert_cm'];ao=5.;loss=ai+ao
    for it in range(80):
        B=eigen(cfg,n,M,phi);z,V,E,w,ids,ds,qual,err,dz=B;ed=make_edges(cfg,B,300,20);p0,j0,h0,en0,r0,out,Q0=steady(ed,len(ids));pairs=[]
        for a,b in itertools.product(range(len(ids)),repeat=2):
            gap=E[ids[a]]-E[ids[b]]
            if gap<=0:continue
            dip=abs(np.dot(w[:,ids[a]]*z,w[:,ids[b]]));gam=hbar/e*1e12*((out[a]+out[b])/2+.5);sig=(eg*e/hbar)*(e*dip*1e-9)**2/(cfg['nr']*epsilon_0*c*e)*gam/((eg-gap)**2+gam**2);pairs.append((a,b,gap,sig))
        a=np.array([p[0] for p in pairs],int);b=np.array([p[1] for p in pairs],int);gap=np.array([p[2] for p in pairs]);sig=np.array([p[3] for p in pairs]);wt=sig/max(sig);coef=G*sig*ns/(L*1e-9)/100
        def state(s):
            Q=Q0.copy()
            for aa,bb,r in zip(a,b,s*wt):Q[bb,aa]+=r;Q[aa,aa]-=r;Q[aa,bb]+=r;Q[bb,bb]-=r
            A=Q.copy();A[-1]=1;rhs=np.zeros(len(ids));rhs[-1]=1;p=np.linalg.solve(A,rhs);return p,float(coef@(p[a]-p[b])),float(max(abs(Q@p)))
        p,darkgain,res=state(0);s=0.
        if darkgain>loss:
            hi=1.
            while state(hi)[1]>loss and hi<1e6:hi*=2
            s=brentq(lambda s:state(s)[1]-loss,0,hi,xtol=1e-12)
        p,gain,res=state(s);don=(np.searchsorted(np.cumsum(cfg['th']),(z[mid*n:(mid+1)*n]+L/2)%L)%2==1).astype(float);don/=don.sum();ne=((w[:,ids]**2)@p).reshape(M,n).sum(0);charge=e*ns*(don-ne)/(dz*1e-9);ff=np.fft.fft(charge);ff[0]=0;ff[1:]/=epsilon_0*cfg['es']*sym[1:];new=np.fft.ifft(ff).real;defect=float(max(abs(new-phi)))
        if defect<2e-8:break
        phi=.5*phi+.5*new
    j=heat=0.
    for aa,bb,d,g,lf,lb,rf,rb in ed:
        x=p[int(aa)]*(lf+rf)-p[int(bb)]*(lb+rb);j+=d*x;heat+=g*x
    flux=s*wt*(p[a]-p[b]);phot=float(sum(flux));det=float(np.dot(flux,gap-eg));J=e*ns*j*1e12;Pin=J*(N*vp+.5+4.5e-8*J);Pout=N*e*ns*1e12*eg*phot*ao/loss
    return dict(field_eV_nm=v['field_eV_nm'],ns_m2=ns,dx_nm=dz,frequency_THz=eg*e/h/1e12,photon_eV=eg,lambda_um=h*c/(eg*e)*1e6,iterations=it+1,poisson_defect_V=defect,match_min=float(min(qual)),darkgain_cm=darkgain,gain_cm=gain,loss_cm=loss,stim_ps=s,stationary_defect_ps=res,J_kAcm2=J/1e7,Pin_area_Wm2=Pin,Pout_area_Wm2=Pout,WPE=Pout/Pin,energy_defect_eV_ps=abs(vp*j-heat-det-eg*phot))
if __name__=='__main__':
    jobs=[(.009,ns,dx) for ns in [8e14,9e14,9.5e14] for dx in [.1,.05]]+[(f,9e14,.05) for f in [.0088,.0091,.0092]]
    with ProcessPoolExecutor(max_workers=4) as pool: rows=list(pool.map(dark,jobs))
    (D/'r5_mid_dark.json').write_text(json.dumps(rows,indent=2));print([(r.get('ns_m2'),r.get('field_eV_nm'),r.get('dx_nm'),r.get('peak_margin_cm'),r.get('match_min'),r.get('J_kAcm2'),r.get('poisson_defect_V')) for r in rows],flush=True)
    sel=[r for r in rows if r.get('peak_margin_cm',-1)>0 and r.get('match_min',0)>.98 and r.get('poisson_defect_V',1)<2e-7 and r.get('J_kAcm2',1e6)<5]
    if sel:
        sel=sorted(sel,key=lambda v:v['peak_margin_cm'],reverse=True)[:2]
        with ProcessPoolExecutor(max_workers=2) as pool: sr=list(pool.map(stimulated,sel))
    else:sr=[]
    (D/'r5_mid_stim.json').write_text(json.dumps(sr,indent=2));print(sr,flush=True)
