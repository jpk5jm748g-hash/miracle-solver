"""V4 independent local floating-point benchmarks; not interval-certified."""
import json, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp, quad
from numpy.polynomial.legendre import leggauss
HERE=Path(__file__).resolve().parent
T=2.; AMP=2.
def field(t):
    v=np.pi*t/T; s=np.sin(v); c=np.cos(v); a=np.pi/T
    return AMP*s**6, 6*AMP*a*s**5*c, 6*AMP*a*a*(5*s**4*c*c-s**6)
def evolve(kz,M,ts,rtol=3e-11,atol=3e-13):
    def rhs(t,y):
        x,v,z=y.reshape(3,-1); u,du,_=field(t); p=kz+u; w=np.hypot(M,p); th=-M*du/w**2
        return np.concatenate((-2*w*v-th*z,2*w*x,th*x))
    y0=np.zeros((3,kz.size)); y0[2]=-1
    sol=solve_ivp(rhs,(0,float(ts[-1])),y0.ravel(),t_eval=ts,method='DOP853',rtol=rtol,atol=atol)
    assert sol.success
    return sol.y.reshape(3,-1,len(ts))
def quantities(kz,M,t,s):
    x,y,z=s; u,du,ddu=field(t); p=kz+u; w=np.hypot(M,p); th=-M*du/w**2
    a=th/(2*w); b=-M*ddu/(4*w**4)+3*M*p*du**2/(4*w**6)
    zp=np.where(z<0,(x*x+y*y)/np.maximum(1-z,1e-300),1+z)
    jraw=p/w*zp-M/w*x; jct=M*M*ddu/(4*w**5)
    j=jraw-jct; en=w*(zp-a*a/2)
    dz=th*x; dw=p*du/w
    dct=M*M*du*ddu/(4*w**5)-5*M*M*p*du**3/(8*w**7)
    den=dw*zp+w*dz-dct; odd=5*M*M*p*du**3/(8*w**7)
    return j,en,den,odd,a,b,zp
def grids(K,nr,na):
    x,wx=leggauss(nr); v,wv=leggauss(na)
    cuts=sorted(set([c for c in [0.,1.,2.,4.,8.,16.,32.,64.,128.] if c<K]+[float(K)]))
    rs=[]; ws=[]
    for a,b in zip(cuts[:-1],cuts[1:]):
        rs.extend((a+b)/2+(b-a)*x/2); ws.extend((b-a)*wx/2)
    r,mu=np.meshgrid(rs,v,indexing='ij'); wr,wm=np.meshgrid(ws,wv,indexing='ij')
    wts=wr*wm*r*r/(2*np.pi**2) # includes two spin states
    return r.ravel(),(r*mu).ravel(),np.sqrt(1+r*r*(1-mu*mu)).ravel(),wts.ravel()
def efficiency_bound(n,T,m=1.):
    R=(3*np.pi**2*n)**(1/3); w=lambda r:np.hypot(m,r)
    umin=2/np.pi**2*quad(lambda r:r*r*w(r),0,R,epsabs=1e-15)[0]
    L=2*T+1/m; d=min(R/2,1/(4*L)); v=(R/2)/w(R/2)
    gap=R*R*v*d*d/(8*np.pi**2)
    return dict(n=n,T=T,pF=R,u_min=umin,finite_time_gap=gap,eta_pauli=2*m*n/umin,eta_finite_time=2*m*n/(umin+gap))
def continuum(K,nr=12,na=14,rtol=3e-11,atol=3e-13):
    r,kz,M,wts=grids(K,nr,na); t=.73; h=2e-4; ts=np.array([t-h,t,t+h,2.0])
    s=evolve(kz,M,ts,rtol,atol)
    j,en,den,odd,*_=quantities(kz,M,t,s[:,:,1]); _,du,_=field(t)
    I=lambda v:float(np.dot(wts,v))
    ep=I(quantities(kz,M,t+h,s[:,:,2])[1]); em=I(quantities(kz,M,t-h,s[:,:,0])[1])
    last=s[:,:,3]; f=quantities(kz,M,2.0,last)[-1]/2; omega=np.hypot(M,kz)
    n=I(f); e=I(2*omega*f); bound=efficiency_bound(n,T)
    assert n>0 and e>=bound['u_min']+bound['finite_time_gap']-1e-8
    row=dict(K=K,n_modes=int(r.size),current=I(j),energy=I(en),denergy=I(den),odd_boundary=I(odd),fd_energy_derivative=(ep-em)/(2*h),ledger_error=abs(I(den)-du*I(j)-I(odd)),norm_error=float(np.max(abs(np.sum(s*s,axis=0)-1))),pair_density=n,out_energy=e,eta_net=2*n/e,finite_time_eta_upper=bound['eta_finite_time'])
    assert row['ledger_error']<1e-9 and row['norm_error']<1e-7
    return row
def spectral(q2,S):
    mass=np.array([.2,.3,.4,.1]); sigma=np.array([4.,16.,64.,256.]); tail=sigma>S
    full=float(np.sum(q2/(q2+sigma)*mass)); error=float(np.sum(q2/(q2+sigma[tail])*mass[tail])); bound=float(q2/(q2+S)*mass.sum())
    assert 0<=error<=bound
    return dict(Q2=q2,S=S,full=full,tail=error,tail_bound=bound)
def main():
    rows=[continuum(K) for K in (4,8,16,32,64)]
    ref=continuum(32,nr=24,na=24,rtol=3e-12,atol=3e-14)
    K=np.array([8.,16.,32.,64.,128.]); kz=K*.3; M=np.sqrt(1+K*K*.91); t=.73
    s=evolve(kz,M,np.array([t]),rtol=8e-13,atol=8e-15)[:,:,0]
    j,en,den,odd,a,b,zp=quantities(kz,M,t,s)
    scaling=[dict(k=float(k),k4_abs_current=float(k**4*abs(jj)),k5_abs_energy=float(k**5*abs(ee)),k4_abs_x_minus_b=float(k**4*abs(xx-bb))) for k,jj,ee,xx,bb in zip(K,j,en,s[0],b)]
    out=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),homogeneous_pulse=rows,refinement=ref,pointwise_tail_samples=scaling,efficiency_bounds=[efficiency_bound(n,t) for n in [1e-3,.01,.1,1.] for t in [.5,2.,10.]],positive_spectral_test=[spectral(1.,s) for s in [4,16,64,256]])
    (HERE/'results_v4.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__':main()
