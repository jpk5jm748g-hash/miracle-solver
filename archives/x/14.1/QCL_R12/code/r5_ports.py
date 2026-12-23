"""Separable 3D PEC rectangular guide, finite dielectric barriers and matched-index output guides.
Exact passive scattering at real frequencies; cold pole solve; first-order metal/gain approximation.
No free-space port, finite-conductivity full-wave or radiation pattern certification.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json,math,itertools,numpy as np
from scipy.optimize import brentq,root,least_squares
from scipy.constants import c,h,e,hbar,epsilon_0,mu_0
from r4_feedback import CFG,eigen,make_edges,steady,D,guide
from concurrent.futures import ProcessPoolExecutor
NR=3.6; NB=1.5; W=14e-6; LZ=.25e-3; N=180; TACT=N*27.09e-9

def mirror(f,w,d):
    k=2*np.pi*f/c;kc=np.pi/w;b=np.lib.scimath.sqrt((NR*k)**2-kc**2);q=np.lib.scimath.sqrt((NB*k)**2-kc**2);z=q*d
    m00=np.cos(z);m01=d*np.sinc(z/np.pi);m10=-q*q*m01
    Y=(1j*b*m00-m10)/(m00-1j*b*m01);r=(1j*b-Y)/(1j*b+Y);t=m00*(1+r)+m01*1j*b*(1-r)
    return r,t,b

def modes(w,d,l=LZ):
    fmin=.010*e/h;fmax=.023*e/h;cut=c/(2*NR*w);assert 2*cut>fmax and c/(2*NR*TACT)>fmax
    ff=np.linspace(max(cut*(1+1e-7),fmin),fmax,10000);rr,tt,bb=mirror(ff,w,d);phase=bb*l+np.unwrap(np.angle(rr));records=[]
    for i in range(len(ff)-1):
        a=int(np.floor(phase[i]/np.pi));b=int(np.floor(phase[i+1]/np.pi))
        if b<=a:continue
        for m in range(a+1,b+1):
            def fun(f):
                r,t,beta=mirror(f,w,d);p=np.angle(r);p+=2*np.pi*round((phase[i]-bb[i]*l-p)/(2*np.pi));return float(beta.real*l+p-m*np.pi)
            f=brentq(fun,ff[i],ff[i+1],xtol=.1);r,t,beta=mirror(f,w,d);R=abs(r)**2;am=-np.log(R)/(l*100);ai=float(guide(w,TACT,f));gamma=NR*2*np.pi*f/c/beta.real;loss=(ai+am)/gamma
            def pole(x):
                z=(x[0]+1j*x[1])*1e12;r,t,b=mirror(z,w,d);p=r*r*np.exp(2j*b*l)-1;return [p.real,p.imag]
            sol=root(pole,[f/1e12,-am*100*c/(2*NR)/1e12/gamma]);fp=complex(*sol.x);res=float(np.linalg.norm(pole(sol.x)));assert sol.success and fp.imag<0 and res<1e-6
            records.append(dict(m=m,f_THz=f/1e12,R=R,passivity_error=float(abs(abs(r)**2+abs(t)**2-1)),material_loss_cm=float(loss),alpha_i_cm=ai,alpha_out_cm=float(am),modal_factor=float(gamma),cold_pole_THz=[fp.real,fp.imag],pole_residual=res))
    return records

def state(T,d,mods,dx=.05,nq=24):
    cfg=CFG['THz'];L=sum(cfg['th']);n=round(L/dx);dz=L/n;M=9;mid=M//2;phi=np.zeros(n);q=2*np.pi*np.fft.fftfreq(n,dz*1e-9);sym=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2;ns=cfg['ns'];A=W*LZ;vp=cfg['field']*L
    eg=np.array([v['f_THz']*1e12*h/e for v in mods]);loss=np.array([v['material_loss_cm'] for v in mods]);extract=np.array([v['alpha_out_cm']/(v['alpha_out_cm']+v['alpha_i_cm']) for v in mods]);
    for it in range(80):
        B=eigen(cfg,n,M,phi);z,V,E,v,ids,ds,qual,err,dz=B;edges=make_edges(cfg,B,T,nq);p0,j0,h0,en0,r0,out,Q0=steady(edges,len(ids));pairs=[]
        for a,b in itertools.product(range(len(ids)),repeat=2):
            g=E[ids[a]]-E[ids[b]]
            if g<=0:continue
            dip=abs(np.dot(v[:,ids[a]]*z,v[:,ids[b]]));gam=hbar/e*1e12*((out[a]+out[b])/2+.2);pairs.append((a,b,g,dip,gam))
        a=np.array([x[0] for x in pairs],int);b=np.array([x[1] for x in pairs],int);gap=np.array([x[2] for x in pairs]);dip=np.array([x[3] for x in pairs]);gam=np.array([x[4] for x in pairs]);sigma=eg[:,None]*e/hbar*(e*dip[None,:]*1e-9)**2/(NR*epsilon_0*c*e)*gam[None,:]/((eg[:,None]-gap[None,:])**2+gam[None,:]**2);wt=sigma/max(sigma.ravel());cg=sigma*ns/(L*1e-9)/100
        def st(s):
            Q=Q0.copy()
            for aa,bb,r in zip(a,b,s@wt):Q[bb,aa]+=r;Q[aa,aa]-=r;Q[aa,bb]+=r;Q[bb,bb]-=r
            H=Q.copy();H[-1]=1;rhs=np.zeros(len(ids));rhs[-1]=1;p=np.linalg.solve(H,rhs);return p,cg@(p[a]-p[b]),float(max(abs(Q@p)))
        s=np.zeros(len(eg));p,dark,res=st(s);margin=dark-loss
        if max(margin)>0:
            found=False
            for k in np.argsort(margin/loss)[::-1]:
                if margin[k]<=0:break
                u=np.zeros(len(eg));u[k]=1
                hi=1.
                while st(hi*u)[1][k]>loss[k] and hi<1e6:hi*=2
                if st(hi*u)[1][k]>loss[k]:continue
                sk=brentq(lambda x:st(x*u)[1][k]-loss[k],0,hi,xtol=1e-11);s0=sk*u
                if max(st(s0)[1]-loss)<1e-7:s=s0;found=True;break
            if not found:
                def f(s):
                    v=(loss-st(s)[1])/loss;return np.sqrt(s*s+v*v)-s-v
                opt=least_squares(f,np.maximum(0,margin/loss),bounds=(0,np.inf),ftol=1e-12,gtol=1e-12,xtol=1e-12,max_nfev=3000);s=opt.x;s[s<1e-8]=0;assert max(abs(f(s)))<1e-6
        p,gain,res=st(s);don=(np.searchsorted(np.cumsum(cfg['th']),(z[mid*n:(mid+1)*n]+L/2)%L)%2==1).astype(float);don/=don.sum();ne=((v[:,ids]**2)@p).reshape(M,n).sum(0);charge=e*ns*(don-ne)/(dz*1e-9);ff=np.fft.fft(charge);ff[0]=0;ff[1:]/=epsilon_0*cfg['es']*sym[1:];new=np.fft.ifft(ff).real;defect=float(max(abs(new-phi)))
        if defect<3e-8:break
        phi=.4*phi+.6*new
    j=heat=0.
    for aa,bb,dd,g,lf,lb,rf,rb in edges:
        x=p[int(aa)]*(lf+rf)-p[int(bb)]*(lb+rb);j+=dd*x;heat+=g*x
    flux=s[:,None]*wt*(p[a]-p[b])[None,:];ph=flux.sum(1);det=float(np.sum(flux*(gap[None,:]-eg[:,None])));opt=float(eg@ph);J=e*ns*j*1e12;Pin=J*A*(N*vp+.5+4.5e-8*J);P=N*e*ns*A*1e12*float(np.dot(eg*ph,extract));active=s>1e-8;ma=gain-loss;assert max(ma)<1e-5 and (not any(active) or max(abs(ma[active]))<1e-5);assert min(p)>=0 and P>=0 and Pin>=P and defect<3e-8
    return dict(T=T,poisson_V=defect,stationary_ps=res,energy_eV_ps=abs(vp*j-heat-det-opt),match_min=float(min(qual)),J_kAcm2=J/1e7,Pin_W=Pin,Pout_W=P,WPE=P/Pin,heat_W=Pin-P,active_f_THz=[mods[i]['f_THz'] for i in range(len(eg)) if active[i]],max_inactive_margin_cm=float(max(ma[~active])) if any(~active) else None)

def run(d):
    mods=modes(W,d);ret=dict(width_um=W*1e6,barrier_um=d*1e6,modes=mods,roots=[])
    for k,rb in [(6.,1e-8),(3.,1e-7)]:
        R=(TACT/(8*k)+rb/2)/(W*LZ);ev={}
        def f(T):
            if T not in ev:ev[T]=state(T,d,mods)
            return T-77-R*ev[T]['heat_W']
        try:
            T=brentq(f,77,300,xtol=1e-6);a=ev[T];ret['roots'].append(dict(k=k,rb=rb,R_KW=R,root=a,heat_defect_K=f(T),local_slope=(f(T+.1)-f(T-.1))/.2))
        except Exception as exc:ret['roots'].append(dict(k=k,rb=rb,error=repr(exc)))
    return ret
if __name__=='__main__':
    ds=[2e-6,4e-6,6e-6,8e-6];rs=[]
    with ProcessPoolExecutor(max_workers=4) as p:
        for a in p.map(run,ds):
            rs.append(a);(D/'r5_ports.json').write_text(json.dumps(rs,indent=2));print(a['barrier_um'],len(a['modes']),a['roots'],flush=True)
