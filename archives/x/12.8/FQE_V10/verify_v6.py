#!/usr/bin/env python3
"""FQE V6: exact rational one-hop certificates and independent finite-Fock checks.
No external solvers or material data. Angular-frequency units, hbar=1.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import factorial, prod, isqrt, pi, sqrt, exp, erfc
import json, sys, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import sici, erf
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parent
ZERO=(0,0,0)
P=((2,ZERO),(1,(1,0,0)))
# B_j entries (outgoing electronic level, incoming level, coefficient).
# H=H0+g sum(a_j^dagger B_j+a_j B_j^dagger).
B=(((1,2,F(1)),(2,1,F(1,4))),
   ((0,1,F(1,4)),(1,2,F(1,4)),(1,1,F(1,4))),
   ((0,2,F(1,5)),(2,0,F(1,5))))
OMEGA=(F(1),F(1,2),F(7,5))
PI_UP=F(355,113)
# Independent rational check of pi < 355/113 using Machin's identity
# pi = 16 atan(1/5) - 4 atan(1/239) and alternating series.
def atan_partial(q,terms):
    return sum(((-1)**k*q**(2*k+1)/F(2*k+1) for k in range(terms)),F(0))
pi_rational_upper=16*atan_partial(F(1,5),11)-4*atan_partial(F(1,239),10)
assert pi_rational_upper<PI_UP

def energy(s): return F(s[0])+sum(w*n for w,n in zip(OMEGA,s[1]))
def weight(s): return prod(factorial(n) for n in s[1])
def plus(v,w,k=F(1)):
    z=defaultdict(F,v)
    for s,c in w.items(): z[s]+=k*c
    return {s:c for s,c in z.items() if c}
def apply(v):
    z=defaultdict(F)
    for (e,n),c in v.items():
        for j,edges in enumerate(B):
            for a,b,x in edges:
                if e==b:
                    m=list(n);m[j]+=1;z[(a,tuple(m))]+=c*x
                if e==a and n[j]:
                    m=list(n);m[j]-=1;z[(b,tuple(m))]+=c*x*n[j]
    return {s:c for s,c in z.items() if c}
def norm2(v): return sum((c*c*weight(s) for s,c in v.items()),F(0))
def frob2(cols): return sum(map(norm2,cols),F(0))
def sqrt_up(q,scale=10**14):
    # Integer arithmetic only, guaranteed outward rounding.
    a=isqrt(q.numerator*scale*scale//q.denominator)
    if F(a*a,scale*scale)<q: a+=1
    assert F(a*a,scale*scale)>=q
    return F(a,scale)

vp=[apply({s:F(1)}) for s in P]
assert [v.get(P[1-i],0) for i,v in enumerate(vp)]==[1,1]
assert all(v.get(P[i],0)==0 for i,v in enumerate(vp))
qvp=[{s:c for s,c in v.items() if s not in P} for v in vp]
assert all(energy(s)!=2 for v in qvp for s in v)
d=min(abs(energy(s)-2) for v in qvp for s in v)
X=[{s:c/(energy(s)-2) for s,c in v.items()} for v in qvp]
R=[plus(apply(x),X[1-i],-1) for i,x in enumerate(X)]
DX=[{s:c*(1+sum(s[1])) for s,c in x.items()} for x in X]
xs,rs,ds=map(frob2,(X,R,DX))
x,r,dx=map(sqrt_up,(xs,rs,ds))
A=2*x+PI_UP*r/2
# Q has EXACT zero-energy-difference multiphoton eigenstates.
resonant=[(1,(0,2,0)),(0,(0,4,0))]
assert all(s not in P and energy(s)==2 for s in resonant)
# fixed E=2; all direct Q channels have a nonzero detuning.
def cert(g,ell):
    eps=A*g+PI_UP*ell/(2*g)+PI_UP*ell*dx/4
    floor=max(F(0),1-eps)**2 if ell else max(F(0),1-eps**2)
    return eps,floor

rows=[]
for exponent in (6,8,10,12):
    ell=F(1,10**exponent)
    # Choose nearby positive rational g. Optimality is only for this error envelope.
    g=F(str(round(sqrt(float(PI_UP*ell/(2*A))),14)))
    eps,floor=cert(g,ell)
    rows.append(dict(loss=str(ell),g=str(g),g_float=float(g),T=pi/(2*float(g)),error_upper=str(eps),error_upper_float=float(eps),probability_lower=str(floor),probability_lower_float=float(floor)))

# Cross-check full (counter-rotating) truncated Fock matrices, with no-jump loss.
def matrix(M):
    basis=[(e,n) for n in product(range(M+1),repeat=3) if sum(n)<=M for e in range(3)]
    idx={s:i for i,s in enumerate(basis)}
    rr=[];cc=[];vv=[]
    for s,j in idx.items():
        for t,c in apply({s:F(1)}).items():
            if t in idx:
                rr.append(idx[t]);cc.append(j);vv.append(float(c)*sqrt(weight(t)/weight(s)))
    mat=coo_matrix((vv,(rr,cc)),shape=(len(basis),len(basis))).tocsr()
    assert np.max(np.abs((mat-mat.T).data),initial=0)<1e-14
    return basis,idx,mat

# Small g makes oscillatory integration expensive. Dense eigensolver for small cutoffs;
# no-jump uses general eigensystem and a residual diagnostic, not an interval proof.
from scipy.linalg import eigh, eig
checks=[]
for M in (3,5,7):
    basis,idx,V=matrix(M)
    diag=np.array([float(energy(s)-2) for s in basis]); Ns=np.array([sum(s[1]) for s in basis])
    ini=np.zeros(len(basis),complex);ini[idx[P[0]]]=1
    target=np.zeros(len(basis),complex);target[idx[P[1]]]=-1j
    for g,ell in ((F(1,100),F(0)),(F(1,1000),F(0)),(F(1,100),F(1,100000)),(F(1,1000),F(1,10000000))):
        eps,lower=cert(g,ell); t=pi/(2*float(g))
        H=V.toarray()*float(g)+np.diag(diag)
        if ell:
            H=H.astype(complex)-.5j*float(ell)*np.diag(Ns+1)
            val,U=eig(H); coeff=np.linalg.solve(U,ini)
        else:
            val,U=eigh(H);coeff=U.T.conj()@ini
        out=U@(np.exp(-1j*val*t)*coeff)
        err=float(np.linalg.norm(out-target)); prob=float(abs(out[idx[P[1]]])**2)
        residual=float(np.linalg.norm(H@U-U*val,ord='fro'))
        assert err<=float(eps)+1e-9 and prob>=float(lower)-1e-9
        checks.append(dict(cutoff=M,dimension=len(basis),g=float(g),loss=float(ell),error=err,bound=float(eps),target_probability=prob,lower=float(lower),norm2=float(np.vdot(out,out).real),eigen_residual_fro=residual))

# Infrared neutral two-kick toy filter: integral 2(1-cos x)/x.
soft=[]
EULER=0.5772156649015328606
for z in (.01,.1,1.,10.,100.):
    exact=2*(EULER+np.log(z)-sici(z)[1])
    integ=quad(lambda u:4*np.sin(u/2)**2/u if u else 0.,0,z,epsabs=1e-12)[0]
    bound=z*z/2 if z<=2 else 2+4*np.log(z/2)
    assert abs(exact-integ)<2e-12 and exact<=bound+1e-12
    soft.append(dict(z=z,integral=float(exact),quadrature=integ,upper=float(bound)))
# UV-subtracted pair interaction: dimensionless r*U/constant and force.
uv=[]
for r_over_sigma in (1.,2.,4.,8.,12.):
    t=r_over_sigma/2
    energy_relerr=erfc(t);force_relerr=erfc(t)+2*t*exp(-t*t)/sqrt(pi)
    upper=exp(-t*t)/(t*sqrt(pi))
    assert energy_relerr<=upper and force_relerr<=upper+2*t*exp(-t*t)/sqrt(pi)
    uv.append(dict(r_over_sigma=r_over_sigma,energy_relative_error=energy_relerr,force_relative_error=force_relerr,energy_error_upper=upper))

out=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),scope='exact rational envelope for a specified three-mode model; finite-matrix and quadrature diagnostics are floating point',one_hop_gap=str(d),global_Q_gap=0,exact_frobenius_squared=dict(X=str(xs),R=str(rs),DX=str(ds)),outward_norm_upper=dict(X=str(x),R=str(r),DX=str(dx),A=str(A)),certificates=rows,finite_matrix_checks=checks,soft_filter=soft,uv_pair=uv)
(ROOT/'verification_v6.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
