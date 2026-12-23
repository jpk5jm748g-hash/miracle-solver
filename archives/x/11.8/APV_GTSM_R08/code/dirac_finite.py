import numpy as np
from scipy.integrate import solve_bvp, quad, cumulative_trapezoid, trapezoid
from scipy.special import erf
import json
alpha=1/137.035999084; z=55*alpha; gamma=np.sqrt(1-z*z); lc=386.15926764
GF=2.2225161464300974e-14
def point(n,k,x):
    nr=n-abs(k); e=1/np.sqrt(1+(z/(nr+gamma))**2); lam=np.sqrt(1-e*e)
    p=[1.]; q=[(gamma+k)/z]
    for j in range(1,nr+1):
        u,v=np.linalg.solve([[gamma+j+k,-z],[z,gamma+j-k]],[lam*p[-1]+(1+e)*q[-1],lam*q[-1]+(1-e)*p[-1]])
        p.append(u); q.append(v)
    f=x**gamma*np.exp(-lam*x)
    P=f*np.polynomial.polynomial.polyval(x,p); Q=f*np.polynomial.polynomial.polyval(x,q)
    return e,P,Q
def solve(n,k,R,tol,xmin,xmax):
    sigma=R/(lc*np.sqrt(3))
    x=np.unique(np.r_[np.geomspace(xmin,0.3,450),np.linspace(.3,xmax,550)])
    e,P,Q=point(n,k,x); norm=np.sqrt(trapezoid(P*P+Q*Q,x)); P/=norm;Q/=norm
    y=np.vstack([P,Q,cumulative_trapezoid(P*P+Q*Q,x,initial=0)])
    def fun(x,y,ep):
        v=-z*erf(x/(np.sqrt(2)*sigma))/x
        P,Q,I=y
        return np.vstack([-k*P/x+(1+ep[0]-v)*Q,k*Q/x+(1-ep[0]+v)*P,P*P+Q*Q])
    def bc(a,b,ep):
        e=ep[0]; v=-z*erf(xmin/(np.sqrt(2)*sigma))/xmin
        small=a[1]-(1-e+v)*xmin*a[0]/3 if k==-1 else a[0]-(1+e-v)*xmin*a[1]/3
        return [small,b[1]+np.sqrt(max(1-e*e,1e-20))/(1+e)*b[0],a[2],b[2]-1]
    sol=solve_bvp(fun,bc,x,y,p=[e],tol=tol,max_nodes=25000)
    assert sol.success,sol.message
    phase=np.sign(sol.sol(1)[0]*point(n,k,np.array([1.]))[1][0])
    return sol,phase
def run(R,tol,xmin,xmax):
    s,ps=solve(1,-1,R,tol,xmin,xmax); p,pp=solve(2,1,R,tol,xmin,xmax)
    sig=R/(lc*np.sqrt(3))
    def fun(t):
        P,Q,_=ps*s.sol(sig*t); U,V,_=pp*p.sol(sig*t)
        return (U*Q-V*P)*np.exp(-t*t/2)/((2*np.pi)**1.5*sig**2*alpha**3)
    v,err=quad(fun,xmin/sig,16,epsabs=1e-7,epsrel=1e-11,points=[1,3,8],limit=200)
    return dict(R=R,tol=tol,xmin=xmin,xmax=xmax,binding_Eh=[(s.p[0]-1)/alpha**2,(p.p[0]-1)/alpha**2],overlap=v,weak_imag_Eh=-GF*73.23*v/(2*np.sqrt(2)),quadrature_error_est=err,max_collocation_rms=[float(max(s.rms_residuals)),float(max(p.rms_residuals))],nodes=[len(s.x),len(p.x)])
out=[run(4.8,1e-6,1e-7,80),run(4.8,1e-8,1e-8,100),run(4.6,1e-8,1e-8,100),run(5.0,1e-8,1e-8,100)]
print(json.dumps(out,indent=2))
