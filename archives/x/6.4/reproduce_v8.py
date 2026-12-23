"""V8: ordinary local NumPy/SciPy diagnostics, no certified interval arithmetic.
Spatial Wilson mean-field finite tori, strengthened relaxed ceiling, SI scales.
"""
from pathlib import Path
import json, math, platform
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.constants import m_e,c,e,hbar,epsilon_0
from reproduce_v7 import capped
ROOT=Path(__file__).resolve().parent
pi=np.pi

def relaxed(n,T,Emax,m=1.,q=1.):
    B=abs(q)*Emax*T/2; D=abs(q)*Emax*T*T/4
    c7=min(pi/2,B/m,D)
    kin=abs(q)*Emax<=3*np.sqrt(3)*m*m
    def s(r): return T*r+np.arctan(r/m)
    def cap(r):
        v=min(c7,D*np.sqrt((m*m+2*r*r/3)/(m*m+r*r)))
        if kin: v=min(v,B/np.hypot(m,max(0.,r-B)))
        return v
    def value(R):
        a=s(R)
        f=lambda r: np.sin(min(cap(r),max(0.,a-s(r))))**2
        inner=brentq(lambda r:a-s(r)-cap(r),0,R,xtol=1e-13) if a>cap(0) else 0.
        def integral(factor):
            points=[v for v in [inner,B] if 0<v<R]; points=sorted(set(points))
            return quad(lambda r:r*r*f(r)*factor(r),0,R,epsabs=1e-12,epsrel=1e-11,points=points,limit=200)[0]
        return integral(lambda r:1)/pi**2,2*integral(lambda r:np.hypot(m,r))/pi**2,inner
    hi=1.
    while value(hi)[0]<n: hi*=2
    R=brentq(lambda R:value(R)[0]-n,0,hi,xtol=1e-13)
    nn,U,r0=value(R); prev=capped(n,T,Emax,q,m)
    r=np.linspace(0,R,100001); F=np.array([np.sin(min(cap(x),max(0.,s(R)-s(x))))**2 for x in r])
    nm=np.trapezoid(r*r*F,r)/pi**2; um=2*np.trapezoid(r*r*np.hypot(m,r)*F,r)/pi**2
    assert abs(nn-n)<1e-10 and abs(nm-n)<1e-8 and abs(um-U)<1e-8 and U>=prev['energy']-1e-10
    return dict(n=n,T=T,Emax=Emax,kinematic_cap_used=bool(kin),outer=R,inner=r0,U=U,eta_v7=prev['eta_capped'],eta_v8=2*m*n/U,mass_check=abs(nm-nn),energy_check=abs(um-U))

def spatial(N,dt,T=.30,a=.8,m=1.,q=.3):
    sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]); ident=np.eye(2)
    al=np.array([np.kron(sx,t) for t in (sx,sy,sz)]); be=np.kron(sz,ident); I4=np.eye(4)
    hops=(-1j*al-be)/(2*a); M=N**3; sites=np.arange(M).reshape(N,N,N)
    coords=np.array(np.unravel_index(np.arange(M),(N,N,N))).T
    src=np.repeat(np.arange(M),3); dirs=np.tile(np.arange(3),M)
    dst=np.stack([np.roll(sites,-1,axis=i).ravel() for i in range(3)],axis=1).ravel()
    I=4*src[:,None,None]+np.arange(4)[None,:,None]; K=4*dst[:,None,None]+np.arange(4)[None,None,:]
    I,K=np.broadcast_arrays(I,K)
    oi=4*np.arange(M)[:,None,None]+np.arange(4)[None,:,None]; oj=4*np.arange(M)[:,None,None]+np.arange(4)[None,None,:]; oi,oj=np.broadcast_arrays(oi,oj)
    h0=(m+3/a)*be
    rows=np.r_[oi.ravel(),I.ravel(),K.ravel()]; cols=np.r_[oj.ravel(),K.ravel(),I.ravel()]
    ht=hops[dirs]; base=np.tile(h0.ravel(),M)
    def ham(A):
        link=ht*np.exp(-1j*q*a*A.ravel())[:,None,None]
        H=coo_matrix((np.r_[base,link.ravel(),link.conj().ravel()],(rows,cols)),shape=(4*M,4*M)).tocsr()
        return H,link
    def curl(F,back=False):
        def d(f,i): return (f-np.roll(f,1,axis=i))/a if back else (np.roll(f,-1,axis=i)-f)/a
        return np.stack((d(F[...,2],1)-d(F[...,1],2),d(F[...,0],2)-d(F[...,2],0),d(F[...,1],0)-d(F[...,0],1)),axis=-1)
    def div(F): return sum((F[...,i]-np.roll(F[...,i],1,axis=i))/a for i in range(3))
    def rho(P): return q/a**3*(np.diag(P).real.reshape(M,4).sum(1).reshape(N,N,N)-2)
    def rhs(A,E,P):
        H,link=ham(A); HP=H@P; dP=-1j*(HP-HP.conj().T)
        J=(-2*q/a**2*np.imag(np.sum(link*P[K,I],axis=(1,2)))).reshape(N,N,N,3)
        return -E,curl(curl(A),True)-J,dP
    # Periodic free Wilson vacuum via Fourier kernel, no repeated dense eigensolve.
    k=2*pi*np.fft.fftfreq(N); ks=np.stack(np.meshgrid(k,k,k,indexing='ij'),axis=-1)
    d=np.sin(ks)/a; mass=m+np.sum(1-np.cos(ks),axis=-1)/a
    Hk=np.einsum('...i,ijk->...jk',d,al)+mass[...,None,None]*be
    om=np.sqrt(np.sum(d*d,axis=-1)+mass*mass)
    pk=.5*(I4-Hk/om[...,None,None]); kernel=np.fft.ifftn(pk,axes=(0,1,2))
    delta=(coords[:,None,:]-coords[None,:,:])%N
    P=kernel[delta[...,0],delta[...,1],delta[...,2]].transpose(0,2,1,3).reshape(4*M,4*M).copy()
    A=np.zeros((N,N,N,3)); G=A.copy(); G[0,0,0,2]=.2*a; E=curl(G,True)
    assert np.max(abs(div(E)-rho(P)))<1e-10
    def energy(A,E,P):
        _,link=ham(A)
        mat=np.sum(np.tile(h0,(M,1,1))*P[oj,oi]).real+2*np.sum(link*P[K,I]).real
        return a**3/2*np.sum(E*E+curl(A)**2)+mat
    e0=energy(A,E,P); steps=round(T/dt); dt=T/steps; eg=[]; gg=[]; wd=[]; pp=[]; trace=[]
    for _ in range(steps):
        Y=(A,E,P); b=rhs(*Y); d=rhs(*[v+dt*w/2 for v,w in zip(Y,b)]); f=rhs(*[v+dt*w/2 for v,w in zip(Y,d)]); g=rhs(*[v+dt*w for v,w in zip(Y,f)]); A,E,P=[v+dt*(j+2*k+2*l+w)/6 for v,j,k,l,w in zip(Y,b,d,f,g)]
        eg.append(abs(energy(A,E,P)-e0)); gg.append(np.max(abs(div(E)-rho(P)))); trace.append(abs(np.sum(abs(P)**2)-np.trace(P).real)); pp.append(np.max(abs(P-P.conj().T)))
        # Exact vector field local Ward residual (not trajectory accuracy).
        _,link=ham(A); J=(-2*q/a**2*np.imag(np.sum(link*P[K,I],axis=(1,2)))).reshape(N,N,N,3)
        H,_=ham(A); HP=H@P; drho=q/a**3*np.diag(-1j*(HP-HP.conj().T)).real.reshape(M,4).sum(1).reshape(N,N,N)
        wd.append(np.max(abs(drho+div(J))))
    assert max(gg)<1e-7 and max(wd)<1e-10 and max(eg)<1e-5
    local=np.r_[E[0,0,0],E[1,0,0],E[0,1,0],E[-1,0,0],E[0,-1,0]]
    return dict(N=N,a=a,m=m,q=q,T=T,dt=dt,local_E=local.tolist(),max_Gauss=float(max(gg)),max_Ward=float(max(wd)),max_energy_drift_total=float(max(eg)),max_trace_idempotency_drift=float(max(trace)),max_hermiticity=float(max(pp)))

def scales():
    Ec=m_e*m_e*c**3/(e*hbar)
    return dict(E_s_V_m=Ec,ideal_each_beam_cycle_averaged_W_cm2=c*epsilon_0*Ec*Ec/8/1e4,pair_rest_J=2*m_e*c*c,field_energy_density_at_Es_J_m3=epsilon_0*Ec*Ec/2)

def main():
    cap=[relaxed(*p) for p in [(.001,.5,2.),(.001,2.,.1),(.01,.5,2.),(.01,2.,.1),(.001,5.,.1),(.01,5.,.1)]]
    data=[spatial(N,.025) for N in [3,5,7]]
    ref=spatial(5,.0125)
    diff=lambda x,y:float(np.max(abs(np.array(x['local_E'])-np.array(y['local_E']))))
    out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),caps=cap,spatial=data,refinement=ref,local_differences={'3_vs_5':diff(data[0],data[1]),'5_vs_7':diff(data[1],data[2]),'N5_dt_refinement':diff(data[1],ref)},SI=scales(),scope='Finite-volume fixed-spacing lattice and relaxed angular optimization only; floating point, no intervals or actual hardware results.')
    (ROOT/'results_v8.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__': main()
