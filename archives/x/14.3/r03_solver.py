"""R03: finite-aperture ray optics, modal projection and conservative 3D heat model.
Synthetic constants inherited from R02. Local NumPy/SciPy; not full-vector Maxwell.
"""
import math,json,sys,platform
from pathlib import Path
import numpy as np
from scipy.special import erf
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad
from scipy.fft import dctn,idctn
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from solver import k,d,Ep,Ef,eta,a0,b,sigma,eps,G,Th,load,C
QE=1.602176634e-19; HC=1.9864458571489286e-25
A0=100*a0; B0=100*b; L=.005; KAP=5.; M=.003; PIN=20.; V0=.005**3
GOPT=eta*Ef/Ep-1; IS0=Ep*QE/(1e-24*1e-3); LAM=HC/(Ep*QE)
def p(T): return 1/(1+np.exp(d/(k*np.asarray(T))))
def apar(T): return A0*p(T),IS0/(1+p(T))
def propagate(I,T,dz):
    """Constant-T exact column flow (scalar monotone equation solved numerically)."""
    a,Is=apar(T); u=I/Is; A=a+B0
    s=(B0+a/(1+u))*dz
    for _ in range(6):
        u1=u*np.exp(-s); l=np.log1p(B0*u*(-np.expm1(-s))/(A+B0*u1))
        s=np.clip(s-(s+(a/B0)*l-A*dz)/(1+a*u1/(A+B0*u1)),B0*dz,A*dz)
    I1=I*np.exp(-s); diff=I*(-np.expm1(-s)); u1=u*np.exp(-s)
    logratio=np.log1p(B0*u*(-np.expm1(-s))/(A+B0*u1))
    R=a*Is/B0*logratio; B=diff-R
    assert np.min(B)>=-1e-8
    return I1,R,B

def shape(a,w,n=40,mode='gauss'):
    if mode=='gauss':
        z,v=np.polynomial.legendre.leggauss(n); x=z*a/2; v=v*a/2
        f=2/(np.pi*w*w)*np.exp(-2*(x[:,None]**2+x[None,:]**2)/w**2)
        area=v[:,None]*v[None,:]
    else:
        edges=np.linspace(-a/2,a/2,n+1); z=np.diff(erf(np.sqrt(2)*edges/w))/2
        area=np.full((n,n),(a/n)**2); f=z[:,None]*z[None,:]/area
    return f,area

def loads(T,a):
    S=2*a*a+4*a*L
    return load+G*(Th-T)+eps*sigma*S*(Th**4-T**4)

def pack(P,I,J,R,B,f,area):
    beta=float(np.sum(f*area)); intercept=P*beta
    r=float(np.sum(R*area)); b=float(np.sum(B*area)); t=float(np.sum(J*area))
    mode=float(np.sum(np.sqrt(f*J)*area)**2) if P>0 else 0.
    clip=P*(1-beta); orth=t-mode; mirror=M*mode; demand=P-(1-M)*mode
    return dict(P0_W=P,beta=beta,active_W=r,background_W=b,transmitted_W=t,mode_W=mode,clip_W=clip,orthogonal_W=orth,mirror_W=mirror,incident_W=demand,optical_lift_W=GOPT*r-b,fluorescence_W=(1+GOPT)*r,pass_residual_W=abs(intercept-r-b-t),ring_residual_W=abs(demand-r-b-clip-orth-mirror))

def ledger(P,T,f,area):
    I=P*f; J,R,B=propagate(I,T,L)
    return pack(P,I,J,R,B,f,area)

def optimal(T,f,area,cap=PIN):
    beta=float(np.sum(f*area)); maxP=cap/(1-(1-M)*beta**2)
    def ev(P): return ledger(P,T,f,area)
    pcap=brentq(lambda P:ev(P)['incident_W']-cap,0,maxP*(1+1e-12),xtol=2e-8)
    opt=minimize_scalar(lambda P:-ev(P)['optical_lift_W'],bounds=(0,pcap),method='bounded',options={'xatol':1e-7})
    P=max([0.,pcap,opt.x],key=lambda P:ev(P)['optical_lift_W']); return ev(P)

def equilibrium(a,w,n=32,cap=PIN):
    f,area=shape(a,w,n)
    fun=lambda T:optimal(T,f,area,cap)['optical_lift_W']-loads(T,a)
    T=brentq(fun,76,150,xtol=1e-8); r=optimal(T,f,area,cap)
    return dict(side_m=a,waist_m=w,T_K=T,**r)

def three_d(a,w,P,N,Nz,Tg):
    f,area=shape(a,w,N,'cell'); dx=a/N; dz=L/Nz; V=dx*dx*dz; S=2*a*a+4*a*L
    faces=np.zeros((N,N,Nz)); faces[0,:,:]+=dx*dz; faces[-1,:,:]+=dx*dz; faces[:,0,:]+=dx*dz;faces[:,-1,:]+=dx*dz;faces[:,:,0]+=dx*dx;faces[:,:,-1]+=dx*dx
    assert abs(faces.sum()-S)<1e-14
    eig=KAP*V*(4*np.sin(np.pi*np.arange(N)/(2*N))[:,None,None]**2/dx**2+4*np.sin(np.pi*np.arange(N)/(2*N))[None,:,None]**2/dx**2+4*np.sin(np.pi*np.arange(Nz)/(2*Nz))[None,None,:]**2/dz**2)
    eig[0,0,0]=1
    def power(T):
        I=P*f; J=I.copy(); rs=[]; bs=[]
        for z in range(Nz):
            J,R,B=propagate(J,T[:,:,z],dz);rs.append(R);bs.append(B)
        r=np.stack(rs,axis=2)*area[:,:,None];b=np.stack(bs,axis=2)*area[:,:,None]
        log=pack(P,I,J,r.sum(axis=2)/area,b.sum(axis=2)/area,f,area)
        return GOPT*r-b,log
    def src(T):
        cool,lg=power(T)
        H=faces*(load/S+G/S*(Th-T)+eps*sigma*(Th**4-T**4))
        return H-cool,lg,float(H.sum())
    dev=np.zeros_like(faces); Tm=Tg
    for it in range(50):
        def fun(t):return float(src(t+dev)[0].sum())
        Tm=brentq(fun,70,150,xtol=2e-13)
        s,lg,H=src(Tm+dev); rhs=dctn(s,type=2,norm='ortho');rhs[0,0,0]=0
        new=idctn(rhs/eig,type=2,norm='ortho'); err=float(np.max(np.abs(new-dev)))
        dev=.3*dev+.7*new
        if err<1e-11:break
    T=Tm+dev; s,lg,H=src(T); eig[0,0,0]=0; res=s-idctn(dctn(T,type=2,norm='ortho')*eig,type=2,norm='ortho')
    assert it<49 and abs(s.sum())<2e-9 and np.max(abs(res))<1e-8
    out=dict(N=N,Nz=Nz,Tmean_K=float(T.mean()),Tmin_K=float(T.min()),Tmax_K=float(T.max()),heat_W=H,res_max_cell_W=float(np.max(abs(res))),res_sum_W=float(abs(s.sum())),iterations=it+1,**lg)
    return out,T

def stability(Tlo,Thi,a,w,P):
    plo,phi=float(p(Tlo)),float(p(Thi)); pmin=d/k/Thi**2*plo*(1-phi); pmax=d/k/Tlo**2*phi*(1-plo)
    amax=A0*phi; hmax=amax+B0; ratio=(pmax/pmin)*(1+phi)**2*math.exp(hmax*L)
    theta=L*(GOPT*amax+B0)*ratio/GOPT
    beta=erf(a/(math.sqrt(2)*w))**2
    optical_gain=math.sqrt(1-M)*beta*math.exp(max(0,amax/8-B0)*L/2)
    Imin=P*2/(math.pi*w*w)*math.exp(-a*a/w**2)*math.exp(-hmax*L)
    Imax=P*2/(math.pi*w*w)
    ht_min=A0*pmin*Imin/((1+Imax/IS0)*(1+phi)**2)
    Cvmax=C(Thi)/V0
    mu=GOPT*(1-theta)*ht_min/Cvmax
    return dict(Tlo_K=Tlo,Thi_K=Thi,relative_feedback_bound=theta,optical_amplitude_contraction_bound=optical_gain,local_fixed_P_thermal_rate_lower_per_s=mu,Imin_W_m2=Imin,Imax_W_m2=Imax)

def main():
    designs=[]
    for a in np.array([5,8,10,12,16,20,24,30])*1e-3:
        for r in [.17,.20,.23,.25,.27,.30,.34,.38]:
            x=equilibrium(a,a*r,24,19.999);designs.append(x)
        best=min([x for x in designs if x['side_m']==a],key=lambda x:x['T_K']);print('geometry',a,best['waist_m'],best['T_K'],flush=True)
    best=min(designs,key=lambda x:x['T_K']); a,w=best['side_m'],best['waist_m']
    checks=[equilibrium(a,w,n,19.999) for n in [24,40,64]]; r=checks[-1]; P=1715.0733788658429; Tg=r['T_K']; assert abs(P-r['P0_W'])<1e-4; print('selected',r,flush=True)
    fields=[]; T=None
    for N,Nz in [(12,6),(24,12),(36,18),(48,24)]:
        out,T=three_d(a,w,P,N,Nz,Tg); fields.append(out);print('3D',out,flush=True)
        if (N,Nz)==(24,12): np.save('r03_certificate_center.npy',T)
    f,area=shape(a,w,48)
    at100=optimal(100,f,area); H=loads(100,a); base=H-load; Qmax=at100['optical_lift_W']; Pneed=brentq(lambda p:ledger(p,100,f,area)['optical_lift_W']-H,0,at100['P0_W']); one=ledger(Pneed,100,f,area)
    useful=Qmax-base; wall=at100['incident_W']/.4+5
    losses=at100['clip_W']+at100['orthogonal_W']+at100['mirror_W']; fluorescence=at100['fluorescence_W']
    no_load=at100['optical_lift_W']-H
    tt=quad(lambda temp:C(temp)*(a*a*L/V0)/(optimal(temp,f,area)['optical_lift_W']-loads(temp,a)),100,300,epsabs=1e-3,epsrel=1e-5)[0]
    result=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()), inputs=dict(a0_m1=A0,b_m1=B0,Is0_W_m2=IS0,eta=eta,g=GOPT,mirror_loss=M,length_m=L,kappa_W_mK=KAP,lambda_m=LAM,pin_W=PIN,heat_capacity_scale=a*a*L/V0),designs=designs,quadrature=checks,fields=fields,at100=at100,at100_load_W=H,wall_COP_max=useful/wall,wall_COP_Carnot_fraction=(useful/wall)/(.5),one_mW=one,wall_COP_1mW=load/(one['incident_W']/.4+5),max_return_fraction_all= no_load/(losses+fluorescence),fluorescence_only_return_fraction=no_load/fluorescence,quasistatic_time_300_to100_s=tt,stability=stability(Tg-1,Tg+1,a,w,P),frozen_optical_bound_300= (1-M)*(erf(a/(math.sqrt(2)*w))**4)*math.cosh((float(apar(300)[0])+B0)*L/4)**2,rayleigh_m=math.pi*w*w/LAM,center_to_end_radius_fraction=math.sqrt(1+(L/2/(math.pi*w*w/LAM))**2)-1)
    Path('r03_results.json').write_text(json.dumps(result,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(6.5,3.8))
    for a0s in sorted(set(x['side_m'] for x in designs)):
        vals=[x for x in designs if x['side_m']==a0s];ax.plot([x['waist_m']/a0s for x in vals],[x['T_K'] for x in vals],marker='.',label=f'{a0s*1000:g} mm')
    ax.set(xlabel='Waist / full crystal side',ylabel='Optimized equilibrium (K)');ax.grid(alpha=.25);ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig('r03_design.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,3.8)); mid=T.shape[1]//2; ext=[0,L*1000,-a*500,a*500]; im=ax.imshow((T[:,mid,:]-T.mean())*1000,origin='lower',aspect='auto',extent=ext,cmap='coolwarm');fig.colorbar(im,ax=ax,label='Temperature minus volume mean (mK)');ax.set(xlabel='Axial coordinate (mm)',ylabel='Transverse coordinate (mm)');fig.tight_layout();fig.savefig('r03_field.pdf');plt.close(fig)
    print(json.dumps({k:v for k,v in result.items() if k not in ['designs','fields','quadrature']},indent=2),flush=True)
if __name__=='__main__':main()
