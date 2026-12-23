"""R5 fixed-wavelength electrothermal temperature nodes, scoped reduced model."""
from r5_mid import *
def stimulated_T(v):
    T=v["T_K"]
    # Retain the fixed 5.08653 um optical energy, not a temperature-wise reoptimized spectrum.
    cfg=copy.deepcopy(base);cfg.update(field=v['field_eV_nm'],ns=v['ns_m2']);L=sum(cfg['th']);n=round(L/v['dx_nm']);dz=L/n;M=9;mid=M//2;phi=np.zeros(n);q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2;ns=cfg['ns'];N=60;vp=cfg['field']*L;freqs=np.array(v['spectrum_energy_eV']);eg=v["photon_eV"];sl=slab(h*c/(eg*e),N*L*1e-9,3.2,3.05);G=sl['gain_z_overlap'];ai=sl['alpha_pert_cm'];ao=5.;loss=ai+ao
    for it in range(80):
        B=eigen(cfg,n,M,phi);z,V,E,w,ids,ds,qual,err,dz=B;ed=make_edges(cfg,B,T,20);p0,j0,h0,en0,r0,out,Q0=steady(ed,len(ids));pairs=[]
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
    return dict(T_K=T,field_eV_nm=v['field_eV_nm'],ns_m2=ns,dx_nm=dz,frequency_THz=eg*e/h/1e12,photon_eV=eg,lambda_um=h*c/(eg*e)*1e6,iterations=it+1,poisson_defect_V=defect,match_min=float(min(qual)),darkgain_cm=darkgain,gain_cm=gain,loss_cm=loss,stim_ps=s,stationary_defect_ps=res,J_kAcm2=J/1e7,Pin_area_Wm2=Pin,Pout_area_Wm2=Pout,WPE=Pout/Pin,energy_defect_eV_ps=abs(vp*j-heat-det-eg*phot))

def job(v):
    try:return stimulated_T(v)
    except Exception as ex:return dict(T_K=v['T_K'],ns_m2=v['ns_m2'],error=repr(ex))
if __name__=='__main__':
    # Old dark data supply spectrum metadata; frozen optical frequency is the R5 stimulated value.
    darks=json.loads((D/'r5_mid_dark.json').read_text());ref=json.loads((D/'r5_mid_fine.json').read_text());jobs=[]
    for r in ref:
        a=next(v for v in darks if v.get('field_eV_nm')==r['field_eV_nm'] and v.get('ns_m2')==r['ns_m2'] and v.get('dx_nm',1)<.075)
        for T in [250,275,300,325,350,375,400,425,450]:jobs.append(dict(a,T_K=T,photon_eV=r['photon_eV']))
    rows=[]
    with ProcessPoolExecutor(max_workers=4) as p:
        for a in p.map(job,jobs):
            rows.append(a);(D/'r6_midthermal.json').write_text(json.dumps(rows,indent=2));print(a,flush=True)
