"""V7: cutoff trajectories and constrained angular relaxation. Local floating point.
No interval certificate, full continuum integration, or microscopic QED simulation.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
from reproduce_v5 import charge, relaxation
pi=math.pi

def forward(K,N,rtol,atol,T=.25,q=6.,m=1.):
    # Fixed-counterterm forward equation of V5, evolve zeta=z+1 directly.
    x,w=leggauss(N); r=K*(x+1)/2; wr=K*w/2
    rr,cc=np.meshgrid(r,x,indexing='ij')
    wt=(wr[:,None]*w[None,:]*rr**2/(4*pi*pi)).ravel()
    kz=(rr*cc).ravel(); M=np.sqrt(m*m+rr**2*(1-cc**2)).ravel(); num=len(kz)
    c=1-charge(K,q,m)
    def src(t): return .02*math.sin(pi*t/T)**6
    def rhs(t,Y):
        (x,y,zeta)=Y[:3*num].reshape(3,num); u,E,W=Y[-3:]
        p=kz+u; om=np.hypot(M,p); d=-M*q*E/om**2
        j=2*q*np.dot(wt,p/om*zeta-M/om*x)
        return np.r_[np.stack([-2*om*y+d*(1-zeta),2*om*x,d*x]).ravel(),q*E,(-j-src(t))/c,-E*src(t)]
    ts=np.linspace(0,T,101)
    sol=solve_ivp(rhs,(0,T),np.zeros(3*num+3),t_eval=ts,method='DOP853',rtol=rtol,atol=atol)
    assert sol.success
    er=[]; nr=[]
    for Y in sol.y.T:
        x,y,zeta=Y[:3*num].reshape(3,num); u,E,W=Y[-3:]; om=np.hypot(M,kz+u)
        er.append(abs(.5*c*E*E+2*np.dot(wt,om*zeta)-W))
        nr.append(np.max(abs(x*x+y*y+(zeta-1)**2-1)))
    assert max(er)<2e-8 and max(nr)<2e-8
    return dict(K=K,N=N,T=T,q=q,m=m,inertia=c,final_E=float(sol.y[-2,-1]),final_u=float(sol.y[-3,-1]),max_ledger_residual=max(er),max_spin_norm_residual=max(nr),time=ts.tolist(),E=sol.y[-2].tolist())

def capped(n,T,Emax,q=1.,m=1.):
    cap=min(pi/2,abs(q)*Emax*T/(2*m),abs(q)*Emax*T*T/4)
    assert cap>0
    s=lambda r:T*r+math.atan(r/m)
    def eval_at(R):
        a=s(R); r0=brentq(lambda r:s(r)-a+cap,0,R,xtol=1e-14) if a>cap else 0.
        f=lambda r: math.sin(min(cap,max(0.,a-s(r))))**2
        c=math.sin(cap)**2
        mass=c*r0**3/3+quad(lambda r:r*r*f(r),r0,R,epsabs=1e-12,epsrel=1e-12)[0]
        en=c*quad(lambda r:r*r*math.hypot(m,r),0,r0,epsabs=1e-12)[0]+quad(lambda r:r*r*math.hypot(m,r)*f(r),r0,R,epsabs=1e-12,epsrel=1e-12)[0]
        return mass/pi**2,2*en/pi**2,r0
    hi=1.
    while eval_at(hi)[0]<n: hi*=2
    R=brentq(lambda r:eval_at(r)[0]-n,0,hi,xtol=1e-13)
    nn,U,r0=eval_at(R); base=relaxation(n,T,m)
    r=np.linspace(0,R,200001); f=np.sin(np.clip(s(R)-T*r-np.arctan(r/m),0,cap))**2
    nm=np.trapezoid(r*r*f,r)/pi**2; um=2*np.trapezoid(r*r*np.hypot(m,r)*f,r)/pi**2
    assert abs(nn-n)<1e-10 and abs(nm-nn)<1e-8 and abs(um-U)<1e-8 and U>=base['U_relaxed']-1e-12
    return dict(n=n,T=T,q=q,m=m,Emax=Emax,angle_cap=cap,occupation_cap=math.sin(cap)**2,outer=R,inner=r0,energy=U,eta_capped=2*m*n/U,eta_v5=base['eta_relaxed'],independent_mass_error=abs(nm-nn),independent_energy_error=abs(um-U))

def spectral_current_example():
    # Atom data only: exact derivative-shell factors; no microscopic QED.
    # nu_j=a delta_(1/j)+b*j delta_j+C delta_2.
    rows=[]
    for j in [10,100,1000,10000]:
        a,b,C=.3,.2,.7; sig=np.array([1/j,2.,float(j)]); wt=np.array([a,C,b*j]);
        # illustrative scalar Schwartz shell test exp(-sigma) on normalized Proca measure.
        test=float(np.dot(wt,sig**2*np.exp(-sig))); target=4*C*math.exp(-2)
        rows.append(dict(j=j,current_test=test,target=target,error=abs(test-target),photon_G_at_1=1+float(np.dot(wt,1/(1+sig)))))
    assert rows[-1]['error']<rows[0]['error']
    return rows

def main():
    cut=[forward(K,N,2e-10,2e-13) for K,N in [(8,18),(12,20),(24,24),(48,34),(96,56),(192,92)]]
    ref=forward(96,72,2e-12,2e-15)
    diff=max(abs(np.array(ref['E'])-np.array(cut[-2]['E'])))
    assert diff<1e-6
    cap=[capped(n,T,Emax) for n,T,Emax in [(0.001,.5,2.),(.001,2.,.1),(.01,.5,2.),(.01,2.,.1),(.001,.5,10.),(.001,2.,2.)]]
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),cutoff_trajectories=cut,refinement_96=ref,max_E_refinement_difference=diff,capped_relaxation=cap,current_shell_examples=spectral_current_example(),scope='Finite-cutoff homogeneous trajectories only; numerical integration of exact relaxed bound, not actual pulse optimization. All comparisons floating point.')
    Path(__file__).with_name('results_v7.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
