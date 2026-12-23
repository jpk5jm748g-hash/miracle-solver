#!/usr/bin/env python3
"""Local Python regressions; analytic proofs are in r06_theory.tex, not inferred from tests."""
import json, math, platform
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.stats import poisson
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(20261202)
errors={'capture_probability':0.,'infinite_purity':0.,'finite_window_purity':0.,'optimum_relative':0.,'cross_source_delay':0.,'thermal_barrier_violation':0.,'relaxation_bound_violation':0.,'passivity_distance':0.,'poisson_tail_violation':0.}
def diag(t,r,G,q=1.):
    if abs(r-G)<1e-12:return q*r*G*t*np.exp(-G*t)
    lo,hi=sorted([r,G]); return q*r*G*np.exp(-lo*t)*(-np.expm1(-(hi-lo)*t))/(hi-lo)
def B(r,G,T,q):
    if abs(r-G)<1e-12:return q*(1-np.exp(-r*T)*(1+r*T))
    return q*(1-(G*np.exp(-r*T)-r*np.exp(-G*T))/(G-r))
for k in range(100):
    r,G,phi,T=np.exp(rng.uniform(-1.5,1.5,4));q=rng.uniform(.2,1)
    if k%10==0:G=r
    p=B(r,G,T,q); a=G+2*phi
    exact=quad(lambda s:r*np.exp(-r*s)*q*(-np.expm1(-G*(T-s))),0,T,epsabs=1e-12)[0]
    errors['capture_probability']=max(errors['capture_probability'],abs(p-exact))
    I=r*G/((r+G)*a)
    numeric=quad(lambda t:2*diag(t,r,G)**2/a,0,np.inf,epsabs=1e-12)[0]
    errors['infinite_purity']=max(errors['infinite_purity'],abs(I-numeric))
    finite=2*quad(lambda t:diag(t,r,G,q)**2*(-np.expm1(-a*(T-t)))/a,0,T,epsabs=1e-12)[0]/p**2
    direct=2*quad(lambda u:quad(lambda t:diag(u,r,G,q)**2*np.exp(-a*(t-u)),u,T,epsabs=1e-12)[0],0,T,epsabs=1e-12)[0]/p**2
    errors['finite_window_purity']=max(errors['finite_window_purity'],abs(finite-direct))
    opt=math.sqrt(2*r*phi); fit=minimize_scalar(lambda x:-r*np.exp(x)/((r+np.exp(x))*(np.exp(x)+2*phi)),bounds=(np.log(opt)-6,np.log(opt)+6),method='bounded')
    errors['optimum_relative']=max(errors['optimum_relative'],abs(np.exp(fit.x)/opt-1))
    ri,rj,Gi,Gj=np.exp(rng.uniform(-1.5,1.5,4))
    cross=ri*rj/(ri+rj)*(1/(rj+Gi)+1/(ri+Gj))
    # Numerically integrate the waiting-time difference density on both sides.
    ref=quad(lambda x:ri*rj/(ri+rj)*(np.exp(-(rj+Gi)*x)+np.exp(-(ri+Gj)*x)),0,np.inf,epsabs=1e-12)[0]
    errors['cross_source_delay']=max(errors['cross_source_delay'],abs(cross-ref))
    assert 0<=finite<=1+1e-9 and abs(finite-I)<=min(1,4*math.sqrt(max(0,1-p/q)))+1e-9
    # Exact quadratic local relaxation reference, plus passive polar projection.
    M=rng.normal(size=(4,4));H=M.T@M+np.eye(4);g=rng.normal(size=4);x=-np.linalg.solve(H,g);m=np.linalg.eigvalsh(H)[0]
    errors['relaxation_bound_violation']=max(errors['relaxation_bound_violation'],np.linalg.norm(x)-np.linalg.norm(g)/m,-.5*g@x-np.linalg.norm(g)**2/(2*m))
    A=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));u,s,vh=np.linalg.svd(A);C=(u*np.minimum(s,1))@vh
    errors['passivity_distance']=max(errors['passivity_distance'],abs(np.linalg.norm(A-C,2)-max(0,s[0]-1)))
    # Robin slab exact profile versus insulating-top barrier.
    kappa=2.;Hh=1.;alpha=rng.uniform(.01,.9)*kappa*np.pi**2/4;q0=rng.uniform(.1,5);h=rng.uniform(0,10);b=math.sqrt(alpha/kappa);z=np.linspace(0,Hh,1001)
    Cc=q0/alpha*(kappa*b*np.sin(b)+h*(1-np.cos(b)))/(kappa*b*np.cos(b)+h*np.sin(b))
    y=q0/alpha*(np.cos(b*z)-1)+Cc*np.sin(b*z);w=q0/alpha*(np.cos(b*(1-z))/np.cos(b)-1)
    errors['thermal_barrier_violation']=max(errors['thermal_barrier_violation'],float(np.max(y-w)),float(-np.min(y)))
    S=rng.uniform(.001,10);K=math.ceil(S)+rng.integers(0,40);n=K+1;bound=np.exp(-S+n*(1+np.log(S/n)))
    errors['poisson_tail_violation']=max(errors['poisson_tail_violation'],float(poisson.sf(K,S)-bound))
assert all(v<1e-8 for k,v in errors.items() if k!='optimum_relative'),errors
assert errors['optimum_relative']<1e-5
out={'cases_per_family':100,'seed':20261202,'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'max_observed_errors_or_positive_violations':errors,'examples':{'required_capture_to_phi_for_I99':2*.99/(1-math.sqrt(.99))**2,'all_photon_power_threshold_N10000':.99**(1/10000),'R05_ring_minimum_amplitude_discrepancy':math.sqrt(1.0117572144729505)-1,'zero_failure_wafers_for_99pct':math.ceil(math.log(.05)/math.log(.99)),'independent_site_zero_failure_trials_for_R05_threshold':math.ceil(math.log(.05)/math.log1p(-.01*8/10700))}}
print(json.dumps(out,indent=2));open('r06_local_checks.json','w').write(json.dumps(out,indent=2)+'\n')
