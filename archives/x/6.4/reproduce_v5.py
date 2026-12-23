"""V5 benchmark: analytic relaxations and homogeneous cutoff forward evolution.
All computations are ordinary local floating point; no quantum many-body solver.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
pi=math.pi

def relaxation(n,T,m=1.,tol=2e-12):
    s=lambda r:T*r+math.atan(r/m)
    def integrals(b):
        a=s(b)
        c=brentq(lambda r:s(r)-(a-pi/2),0,b,xtol=1e-14) if a>pi/2 else 0.
        f=lambda r:math.sin(min(pi/2,max(0.,a-s(r))))**2
        mass=c**3/3+quad(lambda r:r*r*f(r),c,b,epsabs=tol,epsrel=tol)[0]
        energy=quad(lambda r:r*r*math.hypot(m,r),0,c,epsabs=tol,epsrel=tol)[0]+quad(lambda r:r*r*math.hypot(m,r)*f(r),c,b,epsabs=tol,epsrel=tol)[0]
        return mass/pi**2,2*energy/pi**2,c
    R=(3*pi*pi*n)**(1/3)
    hi=max(R,1.)
    while integrals(hi)[0]<n: hi*=2
    b=brentq(lambda r:integrals(r)[0]-n,0,hi,xtol=1e-14)
    nn,U,c=integrals(b)
    pauli=2/pi**2*quad(lambda r:r*r*math.hypot(m,r),0,R,epsabs=tol,epsrel=tol)[0]
    ell=2*T+1/m; d=min(R/2,1/(4*ell)); v=(R/2)/math.hypot(m,R/2)
    old=R*R*v*d*d/(8*pi*pi)
    # Independent composite trapezoidal integration of the final profile.
    r=np.linspace(0,b,200001); f=np.sin(np.clip(s(b)-T*r-np.arctan(r/m),0,pi/2))**2
    nn2=np.trapezoid(r*r*f,r)/pi**2; U2=2*np.trapezoid(r*r*np.hypot(m,r)*f,r)/pi**2
    assert abs(nn-n)<1e-11 and U>pauli+old and abs(nn2-nn)<1e-9 and abs(U2-U)<1e-8
    return dict(n=n,T=T,core=c,outer=b,pauli=pauli,v4_gap=old,U_relaxed=U,eta_pauli=2*m*n/pauli,eta_v4=2*m*n/(pauli+old),eta_relaxed=2*m*n/U,independent_mass_difference=abs(nn2-nn),independent_energy_difference=abs(U2-U))

def charge(K,q,m=1.):
    t=math.asinh(K/m); y=K/math.hypot(K,m)
    return q*q/(4*pi*pi)*(2*(t-y)/3+y**3/9)

def forward(K,q,N,rtol,atol):
    # Radial and angular Gaussian quadrature; fixed canonical cutoff.
    x,w=leggauss(N); r=K*(x+1)/2; wr=K*w/2
    rr,cc=np.meshgrid(r,x,indexing='ij'); weights=(wr[:,None]*w[None,:]*rr**2/(4*pi*pi)).ravel()
    kz=(rr*cc).ravel(); M=np.sqrt(1+rr**2*(1-cc**2)).ravel(); num=len(kz)
    C=charge(K,q); c=1-C
    # use exact C_K, as in theorem; raw current/energy discretized by same quadrature
    def source(t): return .2*math.sin(pi*t/2)**6 if 0<=t<=2 else 0.
    def unpack(y): return y[:3*num].reshape(3,num), y[-3],y[-2],y[-1]
    def rhs(t,y):
        (x,yb,z),u,E,W=unpack(y); p=kz+u; om=np.hypot(M,p); d=-M*q*E/om**2
        j=2*q*np.dot(weights,p/om*(z+1)-M/om*x)
        return np.r_[np.stack([-2*om*yb-d*z,2*om*x,d*x]).ravel(),q*E,(-j-source(t))/c,-E*source(t)]
    init=np.r_[np.zeros(2*num),-np.ones(num),0.,0.,0.]
    ts=np.linspace(0,2,201); sol=solve_ivp(rhs,(0,2),init,t_eval=ts,method='DOP853',rtol=rtol,atol=atol)
    assert sol.success
    err=[]; norm=[]; minimum=0.
    for yy in sol.y.T:
        (x,yb,z),u,E,W=unpack(yy); om=np.hypot(M,kz+u)
        H=.5*c*E*E+2*np.dot(weights,om*(z+1)); err.append(abs(H-W)); norm.append(np.max(abs(x*x+yb*yb+z*z-1))); minimum=min(minimum,H)
    assert max(err)<2e-7 and max(norm)<2e-7
    return dict(K=K,q=q,C=C,inertia=c,N=N,max_energy_ledger_residual=max(err),max_norm_residual=max(norm),minimum_H=minimum,final_u=sol.y[-3,-1],final_E=sol.y[-2,-1],final_work=sol.y[-1,-1])

def polarization(s,K,q):
    return q*q/(4*pi*pi)*quad(lambda r:r*r*(1+2*r*r/3)/(1+r*r)**2.5*s*s/(s*s+4*(1+r*r)),0,K,epsabs=1e-12,epsrel=1e-12)[0]

def main():
    rows=[relaxation(n,T) for n,T in [(0.001,.5),(.001,2),(.001,10),(.01,.5),(.01,2),(.275754940306,2)]]
    q=6.; critical=brentq(lambda K:charge(K,q)-1,.01,1e4); K=2.; r1=forward(K,q,12,2e-10,2e-12); r2=forward(K,q,20,2e-12,2e-14)
    refine=abs(r1['final_E']-r2['final_E'])
    assert refine<2e-7
    poles=[]
    for K in [critical*1.25,critical*2,critical*4,critical*8]:
        hi=1.
        while polarization(hi,K,q)<1: hi*=2
        s=brentq(lambda s:polarization(s,K,q)-1,0,hi)
        poles.append(dict(K=K,C=charge(K,q),positive_growth_exponent=s,residual=abs(polarization(s,K,q)-1)))
    assert all(a['positive_growth_exponent']>b['positive_growth_exponent'] for a,b in zip(poles,poles[1:]))
    # Weighted-measure compactification examples, exact formulas evaluated.
    # nu_N=N delta_N -> contact term; sqrt(N) delta_N -> invisible UV mass.
    examples=[]
    for N in [10.,100.,10000.]:
        x=2.; examples.append(dict(N=N,contact_G=1+N*x/(x+N),invisible_G=1+math.sqrt(N)*x/(x+N),IR_G=1+x/(x+1/N)))
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),angular_relaxation=rows,forward=dict(critical_K=critical,coarse=r1,refined=r2,final_E_difference=refine,supercritical_linear_poles=poles),spectral_examples=examples,scope='Illustrative dimensionless finite-cutoff mean-field and exact relaxed optimization, floating point only; no interacting QED calculation or experiment.')
    Path(__file__).with_name('results_v5.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
