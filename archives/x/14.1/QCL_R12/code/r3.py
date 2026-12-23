"""R3 finite multilevel secular transport/Poisson; not full NEGF. eV,nm,ps."""
import json,itertools
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import linear_sum_assignment
from scipy.special import roots_laguerre,i0e
from scipy.constants import hbar,h,c,e,m_e,epsilon_0,k as kB,mu_0
from scipy.integrate import trapezoid
import qcl as r
from r2 import slab
D=r.D; F=r.F; C=hbar*hbar/(2*m_e*e*1e-18)
CFG={'midIR':dict(th=r.TH,field=r.FIELD,mw=r.MW,mb=r.MB,off=r.OFFSET,es=r.ES,ei=r.EI,elo=r.ELO,ns=1e15,window=(.02,.56),target=(.24,.29),nr=3.2),'THz':dict(th=np.array([2.88,7.45,1.76,15.]),field=.00255,mw=.067,mb=.096,off=.28,es=12.9,ei=10.9,elo=.036,ns=4.5e14,window=(-.025,.16),target=(.010,.023),nr=3.6)}
def eigen(cfg,n,M,phi):
    L=sum(cfg['th']);dz=L/n;z=(np.arange(M*n)+.5)*dz-M*L/2;b=np.searchsorted(np.cumsum(cfg['th']),(z+L/2)%L)%2==0;m=np.where(b,cfg['mb'],cfg['mw']);V=cfg['off']*b-cfg['field']*z-np.tile(phi,M);off=-C*2/(m[:-1]+m[1:])/dz**2;diag=V+np.r_[2*C/m[0]/dz**2,-off]+np.r_[-off,2*C/m[-1]/dz**2];a,bnd=cfg['window'];E,v=eigh_tridiagonal(diag,off,select='v',select_range=(a-cfg['field']*L-.07,bnd+cfg['field']*L+.07));mid=M//2;loc=(v.reshape(M,n,-1)**2).sum(1);ids=np.where((loc[mid]>.5)&(E>a)&(E<bnd))[0]
    trans=np.vstack((np.zeros((n,len(ids))),v[:-n,ids]));ov=abs(trans.T@v)**2;ov[:,ids]=0;rr,cc=linear_sum_assignment(-ov);ds=cc[np.argsort(rr)];qual=ov[np.arange(len(ids)),ds];err=E[ids]-E[ds]-cfg['field']*L
    return z,V,E,v,ids,ds,qual,err,dz

def kernel(cfg,f,dz,g,T,nq):
    nn=2**int(np.ceil(np.log2(len(f)*4)));q=2*np.pi*np.fft.rfftfreq(nn,dz*1e-9);ff=abs(np.fft.rfft(f,nn))**2;x,w=roots_laguerre(nq);kb=kB*T/e;elo=cfg['elo'];nb=1/np.expm1(elo/kb);mass=cfg['mw']*m_e;pref=mass*(e*e*elo*e/(2*epsilon_0)*(1/cfg['ei']-1/cfg['es']))/(2*np.pi*hbar**3)*1e-12;total=0.
    for sg in (1,-1):
        d=g-sg*elo;emin=max(0.,-d);ei=emin+kb*x;ef=ei+d;ki=np.sqrt(2*mass*e*ei)/hbar;kf=np.sqrt(2*mass*e*ef)/hbar;den=np.sqrt((q[None,:]**2+(ki-kf)[:,None]**2)*(q[None,:]**2+(ki+kf)[:,None]**2));total+=pref*2*np.dot(w,trapezoid(ff[None,:]/den,q,axis=1))*np.exp(-emin/kb)*(nb+(sg==1))
    return total

def rough(cfg,z,f,dz,g,T,nq):
    L=sum(cfg['th']);bd=np.concatenate([np.cumsum(cfg['th'])[:-1]-L/2,[-L/2]]);bd=np.concatenate([bd+j*L for j in range(-3,4)]);bd=bd[(bd>z[0])&(bd<z[-1])];amp=np.sum((np.interp(bd,z,f)/(dz*1e-9))**2);mass=cfg['mw']*m_e;lc=8e-9;delta=.15e-9;kb=kB*T/e;x,w=roots_laguerre(nq);ei=kb*x;ef=ei+g;ki=np.sqrt(2*mass*e*ei)/hbar;kf=np.sqrt(2*mass*e*ef)/hbar;arg=ki*kf*lc**2/2
    return mass/hbar**3*(cfg['off']*e)**2*amp*np.pi*delta**2*lc**2*np.dot(w,np.exp(-((ki-kf)*lc)**2/4)*i0e(arg))*1e-12

def make_edges(cfg,B,T,nq):
    z,V,E,v,ids,ds,qual,err,dz=B;edges=[];vp=cfg['field']*sum(cfg['th']);m=len(ids)
    for a,b,d in [(a,b,0) for a in range(m) for b in range(a)]+[(a,b,1) for a in range(m) for b in range(m)]:
        g=E[ids[a]]-E[ids[b]]+d*vp;f=v[:,ids[a]]*v[:,(ids if d==0 else ds)[b]];lo=kernel(cfg,f,dz,abs(g),T,nq);ir=rough(cfg,z,f,dz,abs(g),T,nq);rev=np.exp(-abs(g)*e/(kB*T));fw,bw=(1.,rev) if g>=0 else (rev,1.);edges.append((a,b,d,g,lo*fw,lo*bw,ir*fw,ir*bw))
    return np.array(edges)

def steady(edges,m,stim=None):
    Q=np.zeros((m,m));out=np.zeros(m)
    for a,b,d,g,lf,lb,rf,rb in edges:
        a,b=int(a),int(b);f=lf+rf;t=lb+rb;out[a]+=f;out[b]+=t
        if a!=b:Q[b,a]+=f;Q[a,a]-=f;Q[a,b]+=t;Q[b,b]-=t
    if stim:
        a,b,s=stim;Q[b,a]+=s;Q[a,a]-=s;Q[a,b]+=s;Q[b,b]-=s
    A=Q.copy();A[-1]=1;rhs=np.zeros(m);rhs[-1]=1;p=np.linalg.solve(A,rhs);j=heat=ent=0.
    for a,b,d,g,lf,lb,rf,rb in edges:
        a,b=int(a),int(b);f=p[a]*(lf+rf);t=p[b]*(lb+rb);x=f-t;j+=d*x;heat+=g*x
        if min(f,t)>0:ent+=(f-t)*np.log(f/t)
    return p,j,heat,ent,float(max(abs(Q@p))),out,Q

def solve(tag,T,dx=.1,M=3,nq=16):
    cfg=CFG[tag];L=sum(cfg['th']);n=round(L/dx);dz=L/n;phi=np.zeros(n);q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2
    for it in range(25):
        B=eigen(cfg,n,M,phi);z,V,E,v,ids,ds,qual,err,dz=B;mid=M//2;don=(np.searchsorted(np.cumsum(cfg['th']),(z[mid*n:(mid+1)*n]+L/2)%L)%2==1).astype(float);don/=don.sum();edges=make_edges(cfg,B,T,nq);p,j,heat,ent,res,out,Q=steady(edges,len(ids));ne=((v[:,ids]**2)@p).reshape(M,n).sum(0);charge=e*cfg['ns']*(don-ne)/(dz*1e-9);ff=np.fft.fft(charge);ff[0]=0;ff[1:]/=epsilon_0*cfg['es']*sym[1:];new=np.fft.ifft(ff).real;defect=float(max(abs(new-phi)))
        if defect<2e-7:break
        phi=.3*phi+.7*new
    a0,b0=cfg['target'];pairs=[];nr=cfg['nr'];pure=.5 if tag=='midIR' else .2;freqs=np.linspace(a0,b0,401);spectrum=np.zeros_like(freqs)
    for a,b in itertools.product(range(len(ids)),repeat=2):
        g=E[ids[a]]-E[ids[b]]
        if g<=0:continue
        dip=abs(np.dot(v[:,ids[a]]*z,v[:,ids[b]]));w=hbar/e*1e12*((out[a]+out[b])/2+pure);sig=(g*e/hbar)*(e*dip*1e-9)**2/(nr*epsilon_0*c*w*e);gain=sig*cfg['ns']/(L*1e-9)*(p[a]-p[b])/100;spectrum+=freqs*e/hbar*(e*dip*1e-9)**2/(nr*epsilon_0*c*e)*w/((freqs-g)**2+w*w)*cfg['ns']/(L*1e-9)*(p[a]-p[b])/100
        if a0<g<b0:pairs.append(dict(a=a,b=b,gap_eV=g,dip_nm=dip,HWHM_meV=w*1000,inversion=p[a]-p[b],gain_cm=gain,sigma=sig))
    pair=max(pairs,key=lambda x:x['dip_nm']) if pairs else None
    if tag=='midIR':guide=slab(h*c/(pair['gap_eV']*e),60*L*1e-9,3.2,3.05);G=guide['gain_z_overlap'];ai=guide['alpha_pert_cm']
    else:G=1.;rs=np.sqrt(np.pi*4e12*mu_0/4.1e7);ai=2*rs/(np.sqrt(mu_0/epsilon_0)/3.6*10e-6)/100
    vp=cfg['field']*L;result=dict(tag=tag,T_K=T,dx_nm=dz,periods=M,nq=nq,nstates=len(ids),edges=len(edges),iterations=it+1,poisson_defect_V=defect,match_min=float(min(qual)),match_rms_meV=float(np.sqrt(np.mean(err**2))*1000),p_min=float(min(p)),p_sum=float(sum(p)),stationary_res_ps=res,j_ps=j,J_kAcm2=e*cfg['ns']*j*1e12/1e7,heat_eV_ps=heat,energy_res_eV_ps=abs(vp*j-heat),entropy_kB_ps=ent,chosen=pair,max_material_gain_cm=float(max(spectrum)),max_modal_gain_cm=float(G*max(spectrum)),internal_loss_cm=ai,assumed_outcoupling_cm=5.,peak_margin_cm=float(G*max(spectrum)-ai-5.),energies_eV=E[ids].tolist(),p=p.tolist(),match_quality=qual.tolist(),ladder_error_meV=(err*1000).tolist(),spectrum_energy_eV=freqs.tolist(),spectrum_gain_cm=spectrum.tolist())
    assert min(p)>-1e-12 and res<1e-10 and result['energy_res_eV_ps']<1e-10 and ent>=-1e-10
    result['edge_table']=edges.tolist();result['confinement']=float(G)
    return result
if __name__=='__main__':
    results=[]
    for tag,T,dx,M,nq in [('midIR',300,.1,3,16),('THz',77,.1,3,16),('THz',150,.1,3,16),('THz',261,.1,3,16),('THz',300,.1,3,16),('midIR',300,.05,5,24),('THz',261,.05,5,24)]:
        v=solve(tag,T,dx,M,nq);results.append(v);(D/'r3_transport.json').write_text(json.dumps(results,indent=2));print({k:v[k] for k in ['tag','T_K','nstates','iterations','poisson_defect_V','match_min','match_rms_meV','J_kAcm2','chosen','peak_margin_cm']},flush=True)
