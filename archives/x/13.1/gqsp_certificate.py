"""Generalized QSP: floating proposals, exact Gaussian-rational verification.
Controlled delay factors are EXACT unitary in the abstract gate model.
No assertion of rigorous hardware synthesis, root finding or numerical stability.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import sympy as sp
from sympy import QQ, QQ_I as C
from fractions import Fraction as F
D=10**9
zero=C(0,0); one=C(1,0)
def conj(x): return C(x.x,-x.y)
def rc(x): return C(QQ(round(x.real*D),D),QQ(round(x.imag*D),D))
def target(t,k):
    # z^k sum_{j<=k} (-i t (z+z^-1)/2)^j/j! / (1+2b)
    t=QQ(t.numerator,t.denominator); b=abs(t)**(k+1)/math.factorial(k+1)
    p=[zero]*(2*k+1)
    for j in range(k+1):
        c=C(0,-t/2)**j / C(math.factorial(j),0) / C(1+2*b,0)
        for l in range(j+1): p[k+j-2*l]+=c*math.comb(j,l)
    return p,b

def proposal(p):
    p=np.array([complex(float(x.x),float(x.y)) for x in p]); m=len(p)-1
    r=-np.convolve(p,p[::-1].conj()); r[m]+=1
    roots=np.roots(r[::-1]); inside=roots[np.argsort(abs(roots))[:m]]
    q=np.poly(inside)[::-1]; q*=np.sqrt(max(0.,1-abs(sum(p))**2))/abs(sum(q))
    v=np.vstack([p,q]).T; projectors=[]
    for _ in range(m):
        a=v[-1]; a=a/np.linalg.norm(a); P=np.outer(a,a.conj()); projectors.append(a)
        v=(v@(np.eye(2)-P).T)[:-1]+(v@P.T)[1:]
    return v[0],projectors

def exact_vector(v):
    v=v/np.linalg.norm(v); x=np.array([v[0].real,v[0].imag,v[1].real,v[1].imag]); sign=1 if x[0]>=0 else -1
    u=[QQ(round(float(y)*D),D) for y in x[1:]/(1+sign*x[0])]; s=sum(a*a for a in u); y=[sign*(1-s)/(1+s)]+[2*a/(1+s) for a in u]
    return [C(y[0],y[1]),C(y[2],y[3])]

def apply_projector(a,v):
    n=sum(conj(x)*x for x in a); s=sum((conj(x)*y for x,y in zip(a,v)),zero)/n
    return [x*s for x in a]
def verify(k,t=F(1,2)):
    p,b=target(t,k); v,projs=proposal(p); v=exact_vector(v); initial=v.copy(); assert sum(conj(x)*x for x in v)==one
    coeff=[v]; factors=[]
    for aa in projs[::-1]:
        a=[rc(x) for x in aa]; assert any(x!=zero for x in a); factors.append(a)
        new=[[zero,zero] for _ in range(len(coeff)+1)]
        for j,c in enumerate(coeff):
            pc=apply_projector(a,c)
            for h in range(2):new[j][h]+=c[h]-pc[h];new[j+1][h]+=pc[h]
        coeff=new
    residual=sum(abs(c[0].x-x.x)+abs(c[0].y-x.y) for c,x in zip(coeff,p)); delta=residual+3*b/(1+2*b)
    # Independent exact Laurent autocorrelation of both output components.
    for lag in range(len(coeff)):
        a=sum((sum((conj(x)*y for x,y in zip(coeff[j],coeff[j+lag])),zero) for j in range(len(coeff)-lag)),zero)
        assert a==(one if lag==0 else zero)
    if k==7 and t==F(1,2): assert 2*delta < QQ(1,10**6)
    return {'degree':2*k,'tau':str(t),'coefficient_l1_residual':float(residual),'delta':float(delta),'certified_vector_error_upper':math.sqrt(float(2*delta)), 'delta_exact':str(delta),'queries_controlled_W':2*k,'queries_W_inverse':k,'initial_vector':[str(x) for x in initial],'projector_vectors':[[str(x) for x in a] for a in factors]}
if __name__=='__main__':
    rows=[verify(k) for k in range(2,8)]
    for r in rows: print(r['degree'],r['coefficient_l1_residual'],r['certified_vector_error_upper'])
    Path(__file__).with_name('gqsp_results.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,'sympy':sp.__version__,'rows':rows},indent=2)+'\n')
