#!/usr/bin/env python3
"""Reproducible dimensionless checks of the stated models; not material predictions."""
import csv, json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import solve_continuous_lyapunov
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar
from scipy.stats import binom
ROOT=Path(__file__).resolve().parent

def eta(g, gamma, phi, ki, ke, delta=0.):
    k=ki+ke; a=(gamma+k)/2+phi
    R=2*g*g*a/(a*a+delta*delta)
    return ke*R/(gamma*k+(gamma+k)*R)

def optimum(g,gamma,phi,ki):
    return math.sqrt((ki+gamma)*(ki+4*g*g/gamma)+2*ki*phi)

def dynamics(g,gamma,phi,ki,ke,delta):
    k=ki+ke; a=(gamma+k)/2+phi
    return np.array([[-gamma,0,0,-2*g],[0,-k,0,2*g], [0,0,-a,delta],[g,-g,-delta,-a]],float)

def hom(g,gamma,phi,ki,ke):
    k=ki+ke; a=(gamma+k)/2+phi
    A=np.array([[-gamma,0,-2*g],[0,-k,2*g],[g,-g,-a]])
    H=np.array([[-gamma/2-phi,-g],[g,-k/2]])
    C=np.array([[0,0,1],[0,1,0.]])
    x=np.array([1.,0,0]); E=np.diag([0.,1.])
    S=solve_continuous_lyapunov(A,-np.outer(x,x))
    Q=solve_continuous_lyapunov(H.T,-E)
    I=2*ke**2*np.trace(Q@C@S@C.T)/eta(g,gamma,phi,ki,ke)**2
    residual=max(np.linalg.norm(A@S+S@A.T+np.outer(x,x)),np.linalg.norm(H.T@Q+Q@H+E))
    return float(I),float(residual)

def overlap(a,b,pa,pb,d):
    A=(a+b)/2+pa+pb
    return 2*a*b/(a+b)*A/(A*A+d*d)

def main():
    rng=np.random.default_rng(20261127)
    checks={'max_cavity_linear_integral_error':0.,'max_optimum_relative_error':0.,'max_ode_integral_error':0.,'max_lyapunov_residual':0.,'max_hom_zero_dephasing_error':0.,'max_overlap_quadrature_error':0.}
    for j in range(120):
        g,gamma,ki,phi,ke=10**rng.uniform(-1,1,5); delta=rng.normal()*2
        A=dynamics(g,gamma,phi,ki,ke,delta); x=np.array([1.,0,0,0])
        integ=-np.linalg.solve(A,x)
        y=eta(g,gamma,phi,ki,ke,delta)
        checks['max_cavity_linear_integral_error']=max(checks['max_cavity_linear_integral_error'],abs(ke*integ[1]-y))
        o=optimum(g,gamma,phi,ki)
        q=minimize_scalar(lambda z:-eta(g,gamma,phi,ki,math.exp(z)),bounds=(math.log(o)-8,math.log(o)+8),method='bounded',options={'xatol':1e-12})
        checks['max_optimum_relative_error']=max(checks['max_optimum_relative_error'],abs(math.exp(q.x)/o-1))
        I,r=hom(g,gamma,phi,ki,ke); I0,r0=hom(g,gamma,0.,ki,ke)
        assert -1e-10<=I<=1+1e-10
        checks['max_lyapunov_residual']=max(checks['max_lyapunov_residual'],r,r0)
        checks['max_hom_zero_dephasing_error']=max(checks['max_hom_zero_dephasing_error'],abs(I0-1))
        a,b,pa,pb=10**rng.uniform(-1,1,4); d=rng.normal()*2
        z=2*a*b/(a+b)*quad(lambda t:math.exp(-((a+b)/2+pa+pb)*t)*math.cos(d*t),0,np.inf,epsabs=1e-11)[0]
        checks['max_overlap_quadrature_error']=max(checks['max_overlap_quadrature_error'],abs(z-overlap(a,b,pa,pb,d)))
        if j<12:
            k=ki+ke; T=40/min(gamma,k)
            def f(t,w): return np.r_[A@w[:4],ke*w[1]]
            z=solve_ivp(f,(0,T),np.r_[x,0.],rtol=1e-10,atol=1e-12,method='DOP853').y[4,-1]
            checks['max_ode_integral_error']=max(checks['max_ode_integral_error'],abs(z-y))
    assert checks['max_cavity_linear_integral_error']<1e-10
    assert checks['max_optimum_relative_error']<1e-5
    assert checks['max_ode_integral_error']<1e-8
    assert checks['max_lyapunov_residual']<1e-9
    assert checks['max_hom_zero_dephasing_error']<1e-9
    assert checks['max_overlap_quadrature_error']<1e-8
    with (ROOT/'cavity_examples.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['g','gamma','gamma_phi','kappa_internal','kappa_external_opt','eta_max','HOM_at_eta_opt'])
        for g in [1,5,20]:
            for phi in [0,.1,1]:
                ki=.1; gamma=1.; ke=optimum(g,gamma,phi,ki)
                w.writerow([g,gamma,phi,ki,ke,eta(g,gamma,phi,ki,ke),hom(g,gamma,phi,ki,ke)[0]])
    with (ROOT/'yield_examples.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['N_required','p_site','unredundant_yield','log10_unredundant_yield','M_min_for_0.99_yield','redundant_yield'])
        for n in [100,1000,10000]:
            for p in [.9,.99,.999]:
                m=n
                while binom.sf(n-1,m,p)<.99:m+=1
                w.writerow([n,p,p**n,n*math.log10(p),m,binom.sf(n-1,m,p)])
    result={'seed':20261127,'random_cases':120,'ode_cases':12,'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'checks':checks,'scope':'floating-point consistency tests only; no DFT, no experimental or interval certification','status':'PASS'}
    (ROOT/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
