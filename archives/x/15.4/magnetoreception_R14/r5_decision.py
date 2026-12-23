"""Optimal equal-prior two-direction decision for IID calibrated Bernoulli products.
Numerical binomial tails (not interval arithmetic); probabilities are declared/model inputs.
Also spin-1 quadrupole eigenvalue identity test and exact-order-statistic CI.
"""
from pathlib import Path
import json, math
import numpy as np
from scipy.stats import binom
import r3_spin as r3
ROOT=Path(__file__).resolve().parent

def risk(n,p0,p1):
    a,b=sorted((p0,p1));assert 0<a<b<1
    # log-LR at s counts is s*A+(n-s)*B, threshold s>= n*(-B)/(A-B)
    A=math.log1p((b-a)/a); B=math.log1p(-(b-a)/(1-a))
    t=math.ceil(n*(-B)/(A-B))
    return .5*(binom.sf(t-1,n,a)+binom.cdf(t-1,n,b))
def budget(p0,p1,eps=.05):
    if p0==p1:return None
    lo=0; hi=1
    while risk(hi,p0,p1)>eps:hi*=2
    while hi-lo>1:
        m=(hi+lo)//2
        if risk(m,p0,p1)<=eps:hi=m
        else:lo=m
    # Numerical binomial search is an estimate, not an adjacent-integer certificate.
    # Exact affinity inequalities give independent analytic necessary/sufficient bounds.
    defect=.5*((p1-p0)/(math.sqrt(p1)+math.sqrt(p0)))**2+.5*((p1-p0)/(math.sqrt(1-p1)+math.sqrt(1-p0)))**2
    ell=-math.log1p(-defect)
    return dict(n_estimate=hi,prev_risk=float(risk(hi-1,p0,p1)),risk=float(risk(hi,p0,p1)),affinity_necessary_real=-math.log(4*eps*(1-eps))/(2*ell),affinity_sufficient_real=-math.log(2*eps)/ell)

def main():
    rng=np.random.default_rng(20261127);I=r3.spin(1);err=0
    for j in range(500):
        Q=rng.normal(size=(3,3));Q=(Q+Q.T)/2
        h=sum(Q[a,b]*(I[a]@I[b]+I[b]@I[a])/2 for a in range(3) for b in range(3))
        err=max(err,float(np.max(abs(np.linalg.eigvalsh(h)-np.sort(np.trace(Q)-np.linalg.eigvalsh(Q))))))
    assert err<1e-12
    out=[]
    for file in ('r4_full_spin.csv','r5_quadrupoles.csv'):
        x=np.loadtxt(ROOT/file,delimiter=',',skiprows=1)
        for i in range(6):
            p0,p1=x[i,3],x[6+i,3]
            for g in (1.,.1):
                q0=.5+g*(p0-.5);q1=.5+g*(p1-.5)
                out.append(dict(source=file,gamma=x[i,1],switch_rate=x[i,2],gain=g,p0=q0,p1=q1,**budget(q0,q1)))
    # published hybrid-paper standard-model anisotropy (not measured signal); choose 1/2 baseline only for a scale illustration
    for g in (1.,.1,.01):
        delta=8.5e-5*g; p0=.5-delta/2;p1=.5+delta/2
        out.append(dict(source='hybrid-paper contrast illustration, centered at .5',gain=g,p0=p0,p1=p1,**budget(p0,p1)))
    # exact small-N brute force comparison
    check=0
    for n in range(1,80):
        p0,p1=.28,.37;k=np.arange(n+1);true=.5*np.minimum(binom.pmf(k,n,p0),binom.pmf(k,n,p1)).sum();check=max(check,abs(risk(n,p0,p1)-true))
    assert check<1e-12
    result=dict(spin1_spectral_max_error=err,small_binomial_error=float(check),decisions=out)
    (ROOT/'r5_decision.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':main()
