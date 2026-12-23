#!/usr/bin/env python3
"""R21--R25: exact rational hitting-time / Bellman tests and matrix checks.
Analytic proofs are independent of these numerical checks. All data synthetic.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, factorial, log2, sqrt
from pathlib import Path
import json, re
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.special import xlogy
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'results'; FIG=ROOT/'figures'; counts={}; residuals={}; out={}
def check(g,x):
    assert x,g
    counts[g]=counts.get(g,0)+1
def close(g,a,b,tol=2e-10):
    d=float(np.max(np.abs(np.asarray(a)-np.asarray(b))));residuals[g]=max(d,residuals.get(g,0));check(g,d<=tol)
def H(x):
    x=np.clip(np.asarray(x),0,1);return float(-np.sum(xlogy(x,x))/np.log(2))
def h(x):return H([x,1-x])
def mean_time(q,mu):
    r=[max(a,b)-a for a,b in zip(q,mu)];p=[a/(1-b) for a,b in zip(q,r)];m=len(q)
    return sum((prod((1-p[i])/p[i] for i in S)-(-1)**len(S))/(1-prod(r[i] for i in S)) for k in range(1,m+1) for S in combinations(range(m),k))
def R(x):return sp.Rational(x.numerator,x.denominator)
def transition(m,p):return [prod(p[i] if u>>i&1 else 1-p[i] for i in range(m)) for u in range(2**m)]
def mean_independent(q,mu,check_policy=True):
    m=len(q);n=2**m-1; P=[]
    for s in range(n):
        p=[max(q[i],mu[i]) if s>>i&1 else q[i] for i in range(m)]
        P.append(transition(m,p)[:n])
    T=(sp.eye(n)-sp.Matrix([[R(x) for x in row] for row in P])).inv()*sp.ones(n,1)
    E=F(T[0]);g=1/E
    # Bias h_s = 1 - g T_s for s!=0, h_0=0. All actions including reset.
    v=[1-R(g)*x for x in T]
    if check_policy:
        for s in range(n):
            k=s
            while True:
                p=[mu[i] if k>>i&1 else q[i] for i in range(m)]
                Pk=transition(m,p)
                gap=R(g)+v[s]-R(Pk[-1])-sum(R(Pk[u])*v[u] for u in range(n))
                check('R21_exact_bellman',gap>=0)
                if k==0:break
                k=(k-1)&s
    return E
rng=np.random.default_rng(71025)
for m in range(1,6):
    for _ in range(4 if m<5 else 2):
        q=[F(int(x),8) for x in rng.integers(1,8,m)];mu=[F(int(x),8) for x in rng.integers(0,9,m)]
        check('R21_exact_mean',mean_time(q,mu)==mean_independent(q,mu))
q=[F(1,2),F(1,3),F(1,4)];mu=[F(3,4),F(1,5),F(2,3)]
E=mean_time(q,mu);check('R21_recover_R20',E==F(543,43));out['R21_R20_mean']=str(E)
# Exact state-space graphical OR epidemic, independent comparison to directed/undirected path formula.
def infection(n,edges):
    L=np.zeros((2**n,2**n));
    for s in range(2**n):
        for i,j,r in edges:
            u=s|1<<i|1<<j if s&((1<<i)|(1<<j)) else s
            if u!=s:L[u,s]+=r;L[s,s]-=r
    return L
for n in range(2,8):
    nu=.7;edges=[(i,i+1,nu) for i in range(n-1)];L=infection(n,edges)
    for t in (.1,.7,3,8):
        p=expm(t*L)[:,1];hit=sum(p[s] for s in range(2**n) if s>>(n-1)&1)
        expected=1-np.exp(-nu*t)*sum((nu*t)**k/factorial(k) for k in range(n-1))
        close('R22_path_hit',hit,expected)
# Square two shortest paths: t^2 coefficient = 1 with all rates one.
L=infection(4,[(0,1,1),(0,2,1),(1,3,1),(2,3,1)])
a=np.array([bool(s&8) for s in range(16)],float)
close('R22_shortest_coefficient',a@L[:,1],0);close('R22_shortest_coefficient',a@L@L[:,1]/2,1)
# A direct long-range edge lower and path-matrix envelope. Compare finite cutting by exact OR process.
for n in range(3,8):
    alpha=2.5;edges=[(i,j,(1+j-i)**(-alpha)) for i in range(n) for j in range(i+1,n)]
    L=infection(n,edges); B=np.zeros((n,n))
    for i,j,r in edges:B[i,j]=B[j,i]=r
    for t in (.2,1,4):
        E=expm(t*L);P=E[:,1]; hit=sum(P[s] for s in range(2**n) if s>>(n-1)&1)
        check('R23_longrange',hit+1e-12>=1-np.exp(-t*n**(-alpha)))
        check('R23_longrange',hit<=expm(t*B)[0,n-1]+1e-12)
        k=n//2;initial=sum(1<<j for j in range(k,n));full=sum(E[s,initial] for s in range(2**n) if s&1)
        # Reverse ancestry of output 0 reaches outside iff forward OR from outside reaches 0.
        rev=sum(E[s,1] for s in range(2**n) if s&initial)
        close('R23_exact_truncation',full,rev)
# R24: nondegradability witness and repetition coherent information vs direct matrices.
def rep_ci(p,z,n,u):
    wB=1-u+u*(1-p)**n;wE=1-u+u*p**n
    x=u*p**n/wE if wE else 0; d=4*u*(1-u)*p**n*(1-z**(2*n))/wE**2 if wE else 0
    l=(1+sqrt(max(0,1-d)))/2
    return wE*(h(x)-h(l))-wB*h(u*(1-p)**n/wB if wB else 0)
for _ in range(32):
    p,z,u=rng.uniform(.05,.95,3); v=np.array([z,sqrt(1-z*z),0.]);e0=np.array([1.,0.,0.]);e2=np.array([0.,0.,1.])
    E0=np.outer(e0,e0);E1=p*np.outer(v,v)+(1-p)*np.outer(e2,e2)
    D=(E1-(1-p)*E0)/p
    close('R24_degrading_minor',np.linalg.det(D[:2,:2]),-(1-p)/p*(1-z*z));check('R24_degrading_negative',np.linalg.eigvalsh(D)[0]<0)
    for n in (1,2,3):
        B0=np.diag([1.,0.]);B1=np.diag([1-p,p]);kron=lambda A:__import__('functools').reduce(np.kron,[A]*n)
        B=(1-u)*kron(B0)+u*kron(B1); E=(1-u)*kron(E0)+u*kron(E1)
        close('R24_repetition_ci',rep_ci(p,z,n,u),H(np.linalg.eigvalsh(B))-H(np.linalg.eigvalsh(E)))
# R25: explicit Choi eigenvalues and relative entropy against computational correlated separable state.
for m in range(1,5):
    d=2**m
    for _ in range(5):
        p=rng.dirichlet(np.ones(d));q=float(rng.uniform(0,1));bits=np.arange(d)
        Z=np.array([[(-1)**int(i&j).bit_count() for j in bits] for i in bits])/sqrt(d)
        C=(Z*p)@Z.T
        close('R25_phase_spectrum',np.sort(np.linalg.eigvalsh(C)),np.sort(p))
        close('R25_REE_upper',q*(log2(d)-H(np.linalg.eigvalsh(C))),q*(m-H(p)))
# Quantitative figures and results
p=.8; c2=.6;z=sqrt(c2/p)
low=[]
for n in range(1,13):
    r=minimize_scalar(lambda u:-rep_ci(p,z,n,u)/n,bounds=(1e-10,1-1e-10),method='bounded');low.append(max(0,-r.fun))
out['mixed_channel_repetition_lower']=low
x=np.geomspace(1e-10,.1,150); delta=np.sqrt(1-p+x)-sqrt(1-p);upper=np.minimum(1,[8*d+4*h(d) for d in delta]);
plt.figure(figsize=(6,3.1));plt.loglog(x,upper,label='Continuity converse (capped at 1)');plt.xlabel(r'Excess $p+|c|^2-1$');plt.ylabel('Upper bound (qubits/use)');plt.grid(alpha=.25);plt.legend(fontsize=8);plt.tight_layout();plt.savefig(FIG/'r21_capacity_continuity.pdf');plt.savefig(FIG/'r21_capacity_continuity.png',dpi=150);plt.close()
mvals=list(range(1,11));rates=[float(1/mean_time([F(1,3)]*m,[F(3,4)]*m)) for m in mvals];out['homogeneous_optimal_rate']=rates
plt.figure(figsize=(6,3.1));plt.plot(mvals,rates,'o-');plt.xlabel('Number of elementary links');plt.ylabel('Optimal Bell pairs per slot');plt.grid(alpha=.25);plt.tight_layout();plt.savefig(FIG/'r21_many_link_rates.pdf');plt.savefig(FIG/'r21_many_link_rates.png',dpi=150);plt.close()
# Same two-hop diamond graph, q=3/5 and phase error=1/10 per edge.
out['noisy_diamond_capacity']=2*.6*(1-h(.1))
out.update(checks=counts,total=sum(counts.values()),max_residuals=residuals)
(OUT/'r21_verified_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
