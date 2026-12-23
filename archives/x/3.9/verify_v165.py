#!/usr/bin/env python3
"""Independent numerical checks of V165 projection formulas.
These checks test finite-dimensional identities and Gaussian calculations;
they are NOT a simulation proof of fixed-g DC or Fourier hydrodynamics.
"""
import numpy as np
from scipy.special import logsumexp, ndtr
from scipy.optimize import minimize
from numpy.polynomial.hermite import hermgauss
import json, math, sys
rng=np.random.default_rng(16520261101)
AS=[0.2,0.5,0.85,1.2,1.8,2.0,4.0]
checks={}; maxerrs={a:0.0 for a in AS}; opt_err={a:0.0 for a in AS}
for trial in range(300):
    n=int(rng.integers(2,14))
    f=rng.dirichlet(np.full(2*n,0.6))
    fstar=np.r_[f[n:],f[:n]]
    for alpha in AS:
        w=((f**alpha+fstar**alpha)/2)**(1/alpha)
        z=w.sum(); h=w/z
        d=math.log(np.dot(f**alpha,h**(1-alpha)))/(alpha-1)
        d_star=alpha*math.log(z)/(alpha-1)
        err=abs(d-d_star)
        maxerrs[alpha]=max(maxerrs[alpha],err)
        if err>2e-10: raise AssertionError(('renyi exact',trial,alpha,err))
        # random even competitors: every competitor must be no better
        hh=rng.dirichlet(np.full(n,0.7))/2
        hh=np.r_[hh,hh]
        dd=math.log(np.dot(f**alpha,hh**(1-alpha)))/(alpha-1)
        if dd + 2e-11 < d_star: raise AssertionError(('competitor beat optimum',alpha,dd,d_star))
        if trial < 10 and n<=8:
            def obj(x):
                H=np.r_[x,x]
                return math.log(np.dot(f**alpha,H**(1-alpha)))/(alpha-1)
            X0=np.full(n,0.5/n)
            rr=minimize(obj,X0,method='SLSQP',bounds=[(1e-11,0.5)]*n,
                       constraints={'type':'eq','fun':lambda x: 2*x.sum()-1},
                       options={'maxiter':1200,'ftol':1e-12})
            if not rr.success and abs(rr.fun-d_star)>3e-6:
                raise AssertionError(('optimizer failure',alpha,rr.message))
            opt_err[alpha]=max(opt_err[alpha],abs(rr.fun-d_star))
    tv=np.abs(f-fstar).sum()/2
    zmax=np.maximum(f,fstar).sum()
    if abs(zmax-(1+tv))>1e-13: raise AssertionError('max formula')
    h=(f+fstar)/2
    js=np.dot(f,np.log(f/h))
    if abs(js-0.5*(np.dot(f,np.log(f/h))+np.dot(fstar,np.log(fstar/h))))>1e-12:
        raise AssertionError('JS symmetry')
checks['finite_discrete_trials']=300
checks['renyi_orders']=AS
checks['max_identity_error']=maxerrs
checks['optimizer_max_errors_first_10']=opt_err

nodes,wts=hermgauss(200)
Z=np.sqrt(2)*nodes; wts=wts/np.sqrt(np.pi)
def logcosh(x): return np.logaddexp(x,-x)-np.log(2.)
def ralpha(a,s):
    v=-s*s/2+logsumexp(logcosh(a*s*Z)/a,b=wts)
    return a*v/(a-1)
def rkl(s):
    yy=s+Z
    return np.dot(wts,s*yy-logcosh(s*yy))
def rinfty(s): return np.log(2*ndtr(abs(s)))
kltests={}
for s in [0.0,0.05,0.2,0.7,1.2,2.0,3.0]:
    x=rkl(s)
    v05=ralpha(0.5,s)
    target=-np.log((1+np.exp(-s*s/2))/2)
    if abs(v05-target)>1e-11: raise AssertionError(('half',s,v05,target))
    if s != 0:
        if not (0<x<math.log(2)): raise AssertionError(('kl interval',s,x))
    lo=ralpha(0.999,s); hi=ralpha(1.001,s)
    if abs(lo-x)>0.003 or abs(hi-x)>0.003:
        raise AssertionError(('alpha 1 continuity',s,lo,x,hi))
    ordered=[ralpha(a,s) for a in AS]+[rinfty(s)]
    if not np.all(np.diff(ordered)>-2e-12): raise AssertionError(('alpha monotonic',s,ordered))
    kltests[str(s)]={'R_0.5':v05,'R_1':x,'R_2':ralpha(2.,s),'R_inf':rinfty(s),
                      'R_0.999':lo,'R_1.001':hi}
checks['gaussian_quadrature']=kltests
# fixed N initial small-time curvature on a 2-state pair, t->0
a=0.61
small={}
for alpha in [0.5,1.,2.,4.,np.inf]:
    errors=[]
    for t in [0.03,0.015,0.0075,0.00375]:
        f=np.array([0.5*(1+a*t),0.5*(1-a*t)])
        fs=f[::-1]
        if np.isinf(alpha):
            d=np.log(1+np.abs(f-fs).sum()/2)
            approx=a*t-a*a*t*t/2
        elif alpha==1:
            h=(f+fs)/2
            d=np.dot(f,np.log(f/h))
            approx=alpha*a*a*t*t/2
        else:
            W=((f**alpha+fs**alpha)/2)**(1/alpha)
            d=alpha*np.log(W.sum())/(alpha-1)
            approx=alpha*a*a*t*t/2
        errors.append(abs(d-approx))
    ratios=[errors[i]/errors[i+1] for i in range(3) if errors[i+1]>1e-16]
    if alpha!=np.inf and len(ratios)>1 and not (ratios[-1]>8.0):
        raise AssertionError(('small t fourth order',alpha,ratios))
    if alpha==np.inf and len(ratios)>1 and not (ratios[-1]>5.0):
        raise AssertionError(('small t third order',alpha,ratios))
    small[str(alpha)]={'errors':errors,'refinement_ratios':ratios}
checks['small_time_tests']=small
checks['status']='PASS'
p='/mnt/data/thermal_v165_work/V165_VERIFICATION.json'
open(p,'w').write(json.dumps(checks,ensure_ascii=False,indent=2))
print('V165 VERIFIED: 300 random parity pairs, 7 Renyi orders, independent optimizations, Gaussian limits and small-time curvature')
print('worst exact algebra error',max(maxerrs.values()))
print('worst numerical optimizer error',max(opt_err.values()))
print('gaussian s=1.2:',kltests['1.2'])
