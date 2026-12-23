"""Phenomenological multitransition, multi-longitudinal-mode stimulated Poisson feedback.
TE10 PEC guide with first-order metal loss and prescribed real mirror reflectivity.
Only discrete TE10 longitudinal modes in target band. Off-resonant energy goes to/from bath.
"""
import json,math,itertools
import numpy as np
from scipy.optimize import brentq,least_squares
from scipy.constants import e,h,hbar,c,epsilon_0,mu_0,k as kB
from r4_feedback import CFG,eigen,make_edges,steady,D,guide

def mode_solution(edges,pairs,m,L,ns,w,t,l,alpha):
    # pairs contain a,b,g,dip,HWHM,sigma resonant; all allowed transitions contribute.
    # longitudinal standing-wave frequencies for real positive reflections at both ends.
    nr=3.6;mr=np.arange(1,101);freq=c/(2*nr)*np.sqrt((mr/l)**2+(1/w)**2);eg=freq*h/e;mask=(eg>=.010)&(eg<=.023);eg=eg[mask];freq=freq[mask];mr=mr[mask];assert len(eg)
    a=np.array([x[0] for x in pairs],int);b=np.array([x[1] for x in pairs],int);gap=np.array([x[2] for x in pairs]);gamma=np.array([x[4] for x in pairs]);sig=np.array([x[5] for x in pairs]);sigref=max(sig);sigma=eg[:,None]/gap[None,:]*sig[None,:]*gamma[None,:]**2/((eg[:,None]-gap[None,:])**2+gamma[None,:]**2);weights=sigma/sigref;loss=np.array([float(guide(w,t,f))+alpha for f in freq]);cg=sigma*ns/(L*1e-9)/100
    p0,j0,heat0,ent,res,out,Q0=steady(edges,m)
    def state(s):
        rates=s@weights;Q=Q0.copy()
        for aa,bb,r in zip(a,b,rates):Q[bb,aa]+=r;Q[aa,aa]-=r;Q[aa,bb]+=r;Q[bb,bb]-=r
        A=Q.copy();A[-1]=1;rhs=np.zeros(m);rhs[-1]=1;p=np.linalg.solve(A,rhs);gain=cg@(p[a]-p[b]);return p,gain,Q
    dark=cg@(p0[a]-p0[b]);margin=dark-loss;s=np.zeros(len(eg));candidates=[]
    for z in np.argsort(margin/loss)[::-1]:
        if margin[z]<=0:break
        def f(x):
            s0=np.zeros(len(eg));s0[z]=x;return state(s0)[1][z]-loss[z]
        hi=1.
        while f(hi)>0 and hi<1e5:hi*=2
        if f(hi)>0:continue
        root=brentq(f,0,hi,xtol=1e-12);s0=np.zeros(len(eg));s0[z]=root;p,gain,Q=state(s0)
        if max(gain-loss)<1e-7:candidates.append((s0,p,gain,Q));break
    if candidates:s,p,gain,Q=candidates[0]
    elif max(margin)<=0:p,gain,Q=state(s)
    else:
        # numerical complementarity fallback; no uniqueness claim.
        def fun(s):
            p,gain,Q=state(s);v=(loss-gain)/loss;return np.sqrt(s*s+v*v)-s-v
        r=least_squares(fun,np.maximum(0,margin/loss),bounds=(0,np.inf),ftol=1e-12,gtol=1e-12,xtol=1e-12,max_nfev=2000);s=r.x;s[s<1e-10]=0;p,gain,Q=state(s);assert max(abs(fun(s)))<1e-6
    flux=s[:,None]*weights*(p[a]-p[b])[None,:];ph=flux.sum(1);assert min(ph)>-1e-10
    j=heat=0.
    for aa,bb,d,g,lf,lb,rf,rb in edges:
        x=p[int(aa)]*(lf+rf)-p[int(bb)]*(lb+rb);j+=d*x;heat+=g*x
    detuning=float(np.sum(flux*(gap[None,:]-eg[:,None])));opt=float(eg@ph);outopt=float(np.dot(eg*ph,alpha/loss));res=float(max(abs(Q@p)))
    return dict(p=p,j=j,bath=heat,detuning=detuning,opt=opt,outopt=outopt,res=res,eg=eg,s=s,gain=gain,loss=loss,dark=dark,ph=ph,mr=mr)

def run(T,N=180,w=100e-6,l=.25e-3,alpha=27.6,dx=.05,nq=24):
    cfg=CFG['THz'];L=sum(cfg['th']);n=round(L/dx);dz=L/n;M=9;mid=M//2;phi=np.zeros(n);q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2;ns=cfg['ns'];t=N*L*1e-9;A=w*l;vp=cfg['field']*L
    for it in range(80):
        z,V,E,v,ids,ds,qual,err,dz=eigen(cfg,n,M,phi);edges=make_edges(cfg,(z,V,E,v,ids,ds,qual,err,dz),T,nq);p0,j0,h0,en0,r0,out,Q=steady(edges,len(ids));nr=cfg['nr'];pairs=[]
        for a,b in itertools.product(range(len(ids)),repeat=2):
            g=E[ids[a]]-E[ids[b]]
            if g<=0:continue
            dip=abs(np.dot(v[:,ids[a]]*z,v[:,ids[b]]));gam=hbar/e*1e12*((out[a]+out[b])/2+.2);sigma=(g*e/hbar)*(e*dip*1e-9)**2/(nr*epsilon_0*c*gam*e);pairs.append((a,b,g,dip,gam,sigma))
        sol=mode_solution(edges,pairs,len(ids),L,ns,w,t,l,alpha);p=sol['p'];don=(np.searchsorted(np.cumsum(cfg['th']),(z[mid*n:(mid+1)*n]+L/2)%L)%2==1).astype(float);don/=don.sum();ne=((v[:,ids]**2)@p).reshape(M,n).sum(0);charge=e*ns*(don-ne)/(dz*1e-9);ff=np.fft.fft(charge);ff[0]=0;ff[1:]/=epsilon_0*cfg['es']*sym[1:];new=np.fft.ifft(ff).real;defect=float(max(abs(new-phi)))
        if defect<3e-8:break
        phi=.4*phi+.6*new
    J=e*ns*sol['j']*1e12;Pin=J*A*(N*vp+.5+4.5e-8*J);P=N*e*ns*A*1e12*sol['outopt'];energy=abs(vp*sol['j']-sol['bath']-sol['detuning']-sol['opt']);margin=sol['gain']-sol['loss'];active=sol['s']>1e-8;assert max(margin)<1e-5 and (not any(active) or max(abs(margin[active]))<1e-5);assert energy<1e-10 and sol['res']<1e-10 and defect<3e-8 and P<=Pin and min(p)>=0
    return dict(T=T,dx_nm=dz,nq=nq,iterations=it+1,poisson_defect_V=defect,energy_defect_eV_ps=energy,stationary_defect_ps=sol['res'],J_kAcm2=J/1e7,Pout_W=P,Pin_W=Pin,heat_W=Pin-P,WPE=P/Pin,detuning_bath_eV_ps=sol['detuning'],active_modes=int(sum(active)),mode_numbers=sol['mr'].tolist(),mode_frequencies_THz=(sol['eg']*e/h/1e12).tolist(),intensities_ps=sol['s'].tolist(),gain_cm=sol['gain'].tolist(),dark_gain_cm=sol['dark'].tolist(),loss_cm=sol['loss'].tolist(),max_inactive_margin_cm=float(max(margin[~active])) if any(~active) else None,match_min=float(min(qual)),p=p.tolist())

if __name__=='__main__':
    rows=[];A=100e-6*.25e-3;t=180*27.09e-9
    # direct new multimode electrothermal root, using coarse 0.05 nm reference mesh.
    for k,rb in [(6.,1e-8),(3.,1e-7)]:
        R=(t/(8*k)+rb/2)/A;ev={}
        def f(T):
            if T not in ev:ev[T]=run(T)
            return T-77-R*ev[T]['heat_W']
        try:
            T=brentq(f,77,300,xtol=1e-6);r=ev[T];slope=(f(T+.1)-f(T-.1))/.2;row=dict(k=k,rb=rb,R_KW=R,root=r,heat_defect_K=f(T),local_residual_slope=slope,evals=len(ev))
        except Exception as ex:row=dict(k=k,rb=rb,error=str(ex),evals=len(ev))
        rows.append(row);(D/'r4_modes.json').write_text(json.dumps(rows,indent=2));print(row,flush=True)
