"""R07 model regressions; local Python, not external professional solver."""
import json, math, platform
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize_scalar
from scipy.special import ndtr
from pathlib import Path
rng=np.random.default_rng(20261203)

def load(r,a,t):
    if r==a: return r*t*np.exp(-r*t)
    # stable near equal rates; product with the slower exponential.
    m=min(r,a);d=abs(r-a)
    return r*np.exp(-m*t)*(-np.expm1(-d*t))/d

def load_opt(r,a):
    if r==a:return 1/r, math.exp(-1)
    t=np.log(r/a)/(r-a)
    return t,np.exp(-a*t)

def swap(g,G,k,t):
    D=(G+k)/2;v2=g*g-(G-k)**2/16
    if abs(v2)<1e-14:return g*g*t*t*np.exp(-D*t)
    if v2>0:
        v=np.sqrt(v2);return g*g*(np.sin(v*t)/v)**2*np.exp(-D*t)
    w=np.sqrt(-v2)
    return g*g/(4*w*w)*(np.exp(-(D/2-w)*t)-np.exp(-(D/2+w)*t))**2

def swap_opt(g,G,k):
    D=(G+k)/2;v2=g*g-(G-k)**2/16
    if abs(v2)<1e-14:t=2/D
    elif v2>0:
        v=np.sqrt(v2);t=np.arctan2(2*v,D)/v
    else:
        w=np.sqrt(-v2);t=np.arctanh(2*w/D)/w
    return t,swap(g,G,k,t)

def gauss(T,mu,sig,a,K):
    Z=ndtr((T-mu)/sig)-ndtr(-mu/sig)
    def w(t):return np.exp(-.5*((t-mu)/sig)**2)/(np.sqrt(2*np.pi)*sig*Z)
    def W(t):return np.exp(a*mu+.5*(a*sig)**2)*(ndtr((t-mu-a*sig**2)/sig)-ndtr((-mu-a*sig**2)/sig))/Z
    def B(t):return W(t)+np.exp(a*t)*w(t)/K
    tstar=float(np.clip(mu+sig**2*(a+K),0,T))
    return w,W,B,tstar,1/B(tstar)

errors={x:0. for x in ['capture_integral','capture_optimum','swap_ode','swap_optimum','waveform_integral','waveform_optimum','waveform_probability','coupling_limit','phase_bound','thermal_balance','discrete_release']}
counts={x:0 for x in errors}
def record(k,x):errors[k]=max(errors[k],abs(float(x)));counts[k]+=1
for _ in range(100):
    r,a=np.exp(rng.uniform(-2,2,2));t=rng.uniform(.01,4)
    record('capture_integral',load(r,a,t)-quad(lambda s:r*np.exp(-r*s-a*(t-s)),0,t,epsabs=1e-12)[0])
    ts,p=load_opt(r,a); record('capture_optimum',load(r,a,ts)-p)
    g,G,k=np.exp(rng.uniform(-1,1,3));ts,p=swap_opt(g,G,k)
    sol=solve_ivp(lambda t,y:np.array([-G*y[0]/2-1j*g*y[1],-k*y[1]/2-1j*g*y[0]]),(0,ts),np.array([1+0j,0j]),atol=1e-11,rtol=1e-10)
    record('swap_ode',abs(sol.y[1,-1])**2-p)
    # sample all times through several population-decay times, including both damping regimes
    tgrid=np.linspace(0,max(4*ts,10/min(G,k)),401)
    record('swap_optimum',max(0.,max(swap(g,G,k,tgrid))-p))
    T=rng.uniform(1,5);mu=rng.uniform(.15,.85)*T;sig=rng.uniform(.15,.45)*T;a=rng.uniform(0,.3);K=rng.uniform(.5,5)
    w,W,B,tstar,p=gauss(T,mu,sig,a,K)
    record('waveform_integral',W(T)-quad(lambda t:np.exp(a*t)*w(t),0,T,epsabs=1e-12)[0])
    grid=np.linspace(0,T,1001);record('waveform_optimum',max(0.,max(B(grid))-B(tstar)))
    # Use 99% of the feasible scale to avoid singular roundoff at extreme endpoints.
    p*=.99
    rate=lambda t:p*np.exp(a*t)*w(t)/(1-p*W(t))
    record('coupling_limit',max(0.,max(rate(grid))-K))
    def rhs(t,y):return [-(a+rate(t))*y[0],rate(t)*y[0]]
    sol=solve_ivp(rhs,(0,T),[1.,0.],atol=1e-10,rtol=1e-10)
    record('waveform_probability',sol.y[1,-1]-p)
    prob=rng.dirichlet(np.ones(15));times=np.sort(rng.uniform(0,T,15));D=rng.uniform(0,2);phi=D*times
    I=abs(np.sum(prob*np.exp(1j*phi)))**2;var=np.sum(prob*(times-np.sum(prob*times))**2)
    record('phase_bound',max(0.,1-D*D*var-I))
    weights=rng.dirichlet(np.ones(12)); a0=rng.uniform(.8,1.);m=rng.uniform(.1,.9);A=a0**(-np.arange(1,len(weights)+1));W=np.cumsum(A*weights);B=np.r_[0.,W[:-1]]+A*weights/m
    p=1/max(B); x=1.;actual=[]
    for wj in weights:
        frac=p*wj/(a0*x);record('discrete_release',max(0.,frac-m));actual.append(a0*frac*x);x=a0*x*(1-frac)
    record('discrete_release',max(abs(np.array(actual)-p*weights)))
    R=rng.uniform(.1,2);h=rng.uniform(.1,3);alpha=rng.uniform(0,.9)*(h+1/R);q=rng.uniform(.1,3)
    theta=q/(1/R+h-alpha); record('thermal_balance',theta/R+h*theta-q-alpha*theta)
assert max(errors.values())<2e-7, errors
# Explicit time-normalized design example: independent of any material measurement.
r,hold,g,G,k,K,T,mu,sig=100.,.01,1.,.01,.005,5.,6.,3.,1.
tc,pc=load_opt(r,hold);ts,ps=swap_opt(g,G,k);w,W,B,tstar,pr=gauss(T,mu,sig,k,K)
# desired output window with constant common phase, no additional stage losses
pt=pc*ps*pr;time=tc+ts+T
# Absolute comparison: static direct emission with dephasing not used in this coherent model.
# All sources independent only in this illustrative probability multiplication.
N=10000;required=np.exp(np.log(.99)/N)
example=dict(r=r,hold_loss=hold,g=g,swap_emitter_loss=G,storage_intrinsic_loss=k,K=K,release_T=T,gaussian_center=mu,gaussian_sigma=sig,capture_time=tc,capture_success=pc,swap_time=ts,swap_success=ps,release_success=pr,release_constraint_maximizer=tstar,combined_success=pt,cycle_time=time,log10_all_success_10000=N*np.log10(pt),per_source_for_99pct_all=required,ideal_conditional_purity=1.)
out=dict(seed=20261203,environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),counts=counts,max_observed_errors=errors,example=example)
Path('r07_local_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
