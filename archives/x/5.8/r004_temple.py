"""Exact rational Temple certificate for the five R003 coupled-mode examples.
Floating point is used ONLY to select trial coefficients. All integrals and the
final inequality are recomputed with fractions; no floating eigensolver error
can invalidate a reported bound. hbar=m1=m2=1. Not a material parameter fit.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import json, math
import numpy as np
from scipy.linalg import eigh
P=Path(__file__).resolve().parent

def add_term(p,i,j,c):
    if c: p[i,j]=p.get((i,j),Q(0))+c
    if (i,j) in p and not p[i,j]:del p[i,j]

def operate(p,w1,w2,h):
    out={}
    # H applied to p(x,y)*exp[-(w1*x*x+w2*y*y)/2], factored Gaussian.
    for (i,j),c in p.items():
        if i>=2:add_term(out,i-2,j,-c*i*(i-1)/2)
        if j>=2:add_term(out,i,j-2,-c*j*(j-1)/2)
        add_term(out,i,j,c*(w1*(i+Q(1,2))+w2*(j+Q(1,2))))
        add_term(out,i+2,j,c*(1-w1*w1)/2)
        add_term(out,i,j+2,c*(2-w2*w2)/2)
        add_term(out,i+4,j,c/10)
        add_term(out,i,j+4,c/5)
        add_term(out,i+2,j+2,c*h)
    return out

def trial(w1,w2,h,degree):
    @lru_cache(None)
    def mom(n,w):
        if n%2:return Q(0)
        if n==0:return Q(1)
        return Q(n-1,2)/w*mom(n-2,w)
    def ip(p,q):
        return sum(c*d*mom(i+k,w1)*mom(j+l,w2) for (i,j),c in p.items() for (k,l),d in q.items())
    # Orthogonal even Hermite polynomials for exp(-w x^2), exact coefficients.
    def herms(w,n):
        a=[{0:Q(1)},{1:2*w}]
        for i in range(1,n):
            b={}
            for j,c in a[-1].items():b[j+1]=b.get(j+1,Q(0))+2*w*c
            for j,c in a[-2].items():b[j]=b.get(j,Q(0))-2*i*w*c
            a.append(b)
        return a
    hx,hy=herms(w1,2*degree),herms(w2,2*degree)
    basis=[{(i,j):c*d for i,c in hx[2*k].items() for j,d in hy[2*l].items()} for k in range(degree+1) for l in range(degree+1-k)]
    H=[operate(p,w1,w2,h) for p in basis]
    norm=[ip(p,p) for p in basis]
    n=len(basis)
    A=np.array([[float(ip(p,q))/math.sqrt(float(norm[i]*norm[j])) for j,q in enumerate(H)] for i,p in enumerate(basis)])
    val,vec=eigh((A+A.T)/2,subset_by_index=[0,0]); v=vec[:,0]/np.sqrt(np.array(list(map(float,norm))))
    # Rationalize the Hermite coefficients; exactly evaluate resulting trial.
    v=v/v[0]; cs=[Q(float(c)).limit_denominator(10**14) for c in v]
    p={}
    for c,b in zip(cs,basis):
        for (i,j),d in b.items():add_term(p,i,j,c*d)
    hp=operate(p,w1,w2,h); den=ip(p,p); mean=ip(p,hp)/den; var=ip(hp,hp)/den-mean*mean
    # Quartic Q positive definite; H >= quadratic oscillator H0.
    # Even-even sector first excited >= (1+sqrt(2))/2+2 > 16/5.
    # Full ground state is unique, positive and even under both reflections.
    beta=Q(16,5)
    assert den>0 and var>=0 and mean<beta
    lower=mean-var/(beta-mean)
    return dict(degree=degree,basis_size=n,w1=str(w1),w2=str(w2),mean=str(mean),variance=str(var),lower=str(lower),upper=str(mean),beta=str(beta),poly=[[i,j,str(c)] for (i,j),c in sorted(p.items())],lower_float=float(lower),upper_float=float(mean),width=float(mean-lower))

old=json.loads((P/'coupled_nuclear_bounds.json').read_text())['rows']
results=[]
for row in old:
    h=Q(row['h']); w1,w2=map(Q,row['upper_omega'])
    assert Q(1,50)-h*h/4>0
    trials=[trial(w1,w2,h,d) for d in (2,3,4,5)]
    best=min(trials,key=lambda a:a['width'])
    lo=max(Q(best['lower']),Q(row['lower'])); hi=min(Q(best['upper']),Q(row['upper']))
    assert lo<=hi and hi-lo<Q(row['upper'])-Q(row['lower'])
    results.append(dict(h=str(h),old_lower=row['lower'],old_upper=row['upper'],lower=str(lo),upper=str(hi),lower_float=float(lo),upper_float=float(hi),width=float(hi-lo),improvement=float((Q(row['upper'])-Q(row['lower']))/(hi-lo)),trial=best,all_trials_summary=[{k:t[k] for k in ['degree','basis_size','lower_float','upper_float','width']} for t in trials]))
    print(h, f'{float(lo):.10f} {float(hi):.10f} width={float(hi-lo):.4g} improvement={results[-1]["improvement"]:.3g}',flush=True)
(P/'r004_temple.json').write_text(json.dumps(dict(method='exact rational Gaussian polynomial residual/Temple bound in even-even sector; floating selection only',rows=results),indent=2)+'\n')
