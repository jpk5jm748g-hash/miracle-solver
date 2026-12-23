"""V6: spectral inverse identities and explicit analytic occupation-gap bounds.
Ordinary floating point; not a nonlinear continuum simulation or interval proof.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
from reproduce_v5 import relaxation

pi=math.pi

def spectral(q=6., m=1.):
    alpha=q*q/(4*pi); b=alpha/(3*pi)
    def P(w):
        return (2*alpha/pi)*quad(lambda x:x*(1-x)*math.log1p(w*x*(1-x)/m**2),0,1,epsabs=1e-13,epsrel=1e-13)[0]
    def Pprime(w):
        return (2*alpha/pi)*quad(lambda x:(x*(1-x))**2/(m*m+w*x*(1-x)),0,1,epsabs=1e-13,epsrel=1e-13)[0]
    L=brentq(lambda x:P(x)-1,1e-12,1e5,xtol=1e-12)
    kappa=1/(L*Pprime(L))
    # l=log(sigma/(4m^2)). h(sigma)dsigma = density(l)dl.
    def rho_real(l):
        v=math.sqrt(-math.expm1(-l)); invy=math.exp(-l)/4
        rho=b*(1+2*invy)*v
        real=b*(-5/3-4*invy+(1+2*invy)*v*(l+2*math.log1p(v)))
        return rho, real
    def dens(l):
        rho, real=rho_real(l)
        return rho/((1-real)**2+(pi*rho)**2)
    mass, err=quad(dens,0,np.inf,epsabs=2e-12,epsrel=2e-12,limit=500)
    # Independent timelike real-part check by Feynman parameter integral split at roots.
    realchecks=[]
    for y in [4.01,5.,10.,100.,10000.]:
        v=math.sqrt(1-4/y); roots=[(1-v)/2,(1+v)/2]
        val=(2*alpha/pi)*quad(lambda x:x*(1-x)*math.log(abs(1-y*x*(1-x))),0,1,points=roots,epsabs=1e-10,epsrel=1e-10,limit=500)[0]
        real=rho_real(math.log(y/4))[1]
        realchecks.append(dict(y=y,closed_form=real,quadrature=val,error=abs(real-val)))
    rows=[]
    for w in [0.1*m*m,m*m,10*m*m,L*.7,L*1.3,L*10]:
        def integrand(l):
            e=math.exp(-l)
            return dens(l)*w*e/(w*e+4*m*m)
        val, est=quad(integrand,0,np.inf,epsabs=2e-12,epsrel=2e-12,limit=500)
        recon=1-kappa*w/(w-L)+val
        direct=1/(1-P(w))
        rows.append(dict(w=w,direct=direct,spectral=recon,error=abs(direct-recon),quad_error_estimate=est))
    assert abs(mass-(kappa-1))<1e-9
    assert max(r['error'] for r in rows)<1e-9
    assert max(r['error'] for r in realchecks)<1e-7
    return dict(m=m,q=q,alpha=alpha,L=L,landau_frequency=math.sqrt(L),kappa=kappa,continuum_mass=mass,mass_quadrature_error_estimate=err,mass_identity_residual=abs(mass-kappa+1),g_zero_residual=abs(1-kappa+mass),inverse_checks=rows,real_boundary_checks=realchecks)

def gap(n,T,m=1.):
    base=relaxation(n,T,m); R=base['outer']; D=T+1/m; d=T+m/(m*m+R*R)
    M3=240*math.exp(m*T)/m**3; B3=4*D**3+12*D/m**2+10/m**3
    h=min(R/8,pi/(8*D),d*d/(2*(M3+11*B3/6)))
    d0=d*d*h*h/16; ell=d0/(4*D); v=(R/4)/math.hypot(m,R/4)
    delta=R*R*d0*v*ell*ell/(8*pi*pi)
    # Independent actual third finite difference of the relaxed edge, compare analytic lower bound.
    s=lambda r:T*r+math.atan(r/m)
    f=lambda r:math.sin(min(pi/2,max(0.,s(R)-s(r))))**2
    third=f(R+h)-3*f(R)+3*f(R-h)-f(R-2*h)
    assert abs(third)>=d*d*h*h-11*B3*h**3/6-1e-14
    assert delta>0 and ell<=h
    return dict(n=n,T=T,outer=R,h=h,d0=d0,ell=ell,delta_energy=delta,relaxed_energy=base['U_relaxed'],eta_relaxed=base['eta_relaxed'],ceiling_decrease_fraction=base['eta_relaxed']*delta/(base['U_relaxed']+delta),third_difference=third,third_difference_lower=d*d*h*h-11*B3*h**3/6)

def spectral_defects():
    # Algebraic examples, not measured or interacting photon spectral data.
    # nu_N = C delta_2 + a delta_(1/N) + b*N delta_N.
    rows=[]; a=.3; b=.2; C=.7; x=2.
    for N in [10.,100.,10000.,1e6]:
        G=1+C*x/(x+2)+a*x/(x+1/N)+b*N*x/(x+N)
        target=1+C*x/(x+2)+a+b*x
        # continuous compactified shell-test surrogate B_sigma=e^(-sigma), not an actual tensor two-point calculation
        shell=1+C*math.exp(-2)+a*math.exp(-1/N)+b*N*math.exp(-N)
        limit=1+C*math.exp(-2)+a
        rows.append(dict(N=N,G=G,G_limit=target,amplitude_error=abs(G-target),test_integral=shell,test_limit=limit,test_error=abs(shell-limit)))
    return rows

def main():
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),spectral_inverse=spectral(),explicit_gaps=[gap(n,T) for n,T in [(.001,.5),(.001,2),(.001,10),(.01,.5),(.01,2),(.275754940306,2)]],spectral_examples=spectral_defects(),scope='Floating-point quadrature of exact linear inverse identities and analytical gap formulas. No nonlinear continuum trajectory, microscopic interacting QED, physical apparatus or experiment simulated.')
    Path(__file__).with_name('results_v6.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
