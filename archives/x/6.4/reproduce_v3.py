"""V3: fixed-lattice source work, spectral response, and locality-tail checks.
Ordinary double precision, not interval arithmetic. All quantities dimensionless m=1.
"""
import json, math, numpy as np
from scipy.integrate import solve_ivp, quad
from pathlib import Path
HERE=Path(__file__).resolve().parent

def pulse(T, N=3, rtol=2e-9, atol=2e-11):
    m=a=q=1.; V=(N*a)**3
    k=2*np.pi*np.fft.fftfreq(N,d=a); kx,ky,kz=np.meshgrid(k,k,k,indexing='ij'); kx,ky,kz=[v.ravel() for v in (kx,ky,kz)]
    transverse=np.hypot(np.sin(kx),np.sin(ky)); base=m+2-np.cos(kx)-np.cos(ky)
    def d(u):
        z=kz+u
        return np.stack((np.sin(z),transverse,base+1-np.cos(z)),axis=-1)
    d0=d(0); en=np.linalg.norm(d0,axis=-1); s0=-d0/en[:,None]
    n=len(en); init=np.concatenate((np.stack((s0,s0)).ravel(),[0.,0.]))
    eps=1/T; K=8*np.pi/3
    def field(t):
        s=t/T; z=np.pi*s; w=np.sin(z); c=np.cos(z); g=K*w**4; gp=4*K*np.pi*w**3*c; gpp=4*K*np.pi**2*(3*w*w*c*c-w**4)
        return eps*g*np.cos(2*t),eps**2*gp*np.cos(2*t)-2*eps*g*np.sin(2*t),eps**3*gpp*np.cos(2*t)-4*eps**2*gp*np.sin(2*t)-4*eps*g*np.cos(2*t)
    def rhs(t,y):
        u,du,ddu=field(t); ss=y[:-2].reshape(2,n,3); dd=d(u); dp=np.stack((np.cos(kz+u),np.zeros(n),np.sin(kz+u)),axis=-1)
        deriv=2*np.cross(dd[None,:,:],ss)*np.array([1,-1])[:,None,None]
        power=du*(np.sum(dp*ss)+V*ddu/q**2)
        return np.r_[deriv.ravel(),max(power,0.),max(-power,0.)]
    sol=solve_ivp(rhs,(0,T),init,method='DOP853',rtol=rtol,atol=atol,max_step=.10)
    assert sol.success
    s=sol.y[:-2,-1].reshape(2,n,3); f=(1+np.sum(s*d0[None,:,:],axis=-1)/en)/2
    pairs=float(f.sum()); energy=float(np.sum(2*en*f)); wp,wn=sol.y[-2:,-1]; err=abs(wp-wn-energy)
    out=dict(T=T,N=N,pairs=pairs,energy=energy,positive_work=float(wp),returned_work=float(wn),eta_positive=float(2*pairs/wp),eta_net=float(2*pairs/energy),ledger_error=float(err),spin_norm_error=float(np.max(abs(np.linalg.norm(s,axis=-1)-1))))
    assert err<5e-6 and out['spin_norm_error']<1e-7 and out['eta_positive']<=1+1e-7
    return out

def polarization(y,alpha):
    return 2*alpha/np.pi*quad(lambda x:x*(1-x)*np.log1p(y*x*(1-x)),0,1,epsabs=1e-13)[0]
def spectral(y,alpha,S=None):
    # change variable v=sqrt(1-4/s), s=4/(1-v^2), eliminates infinite endpoint
    end=1. if S is None else np.sqrt(1-4/S)
    return alpha/(3*np.pi)*quad(lambda v: y*v*v*(3-v*v)/(4+y*(1-v*v)),0,end,epsabs=1e-13)[0]

def main():
    runs=[pulse(T) for T in [20,40,80,160,320,640]]; ref=pulse(80,rtol=2e-11,atol=2e-13)
    assert abs(ref['eta_positive']-runs[2]['eta_positive'])<2e-6
    assert runs[-1]['eta_positive']>runs[0]['eta_positive']
    alpha=1/137.035999084; rows=[]
    for y in [0.01,1.,10.,100.,10000.]:
        p=polarization(y,alpha); sp=spectral(y,alpha); S=1e6; trunc=spectral(y,alpha,S); bound=alpha/(3*np.pi)*y/S
        assert abs(p-sp)<1e-10 and -1e-12<=p-trunc<=bound+1e-12
        rows.append(dict(y=y,feynman=p,spectral=sp,tail=p-trunc,tail_bound=bound))
    # log10(Q_L/m), exponentially small correction below displayed precision
    log10_scale=(3*np.pi/alpha+5/3)/(2*np.log(10))
    # short-time local Dyson majorant for initial support size 4, b=4, x=0.25
    # M=1 => tail geometric, 2||O|| x^n/(1-x)
    locality=[dict(distance_steps=n,tail=2*0.25**n/(1-0.25)) for n in [4,8,16,32]]
    out=dict(pulses=runs,refinement=ref,polarization=rows,one_loop_log10_Q_over_m=float(log10_scale),locality_majorant=locality)
    (HERE/'results_v3.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__':main()
