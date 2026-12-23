#!/usr/bin/env python3
"""Exact finite regressions for R23. No numerical SIC existence claim."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from pathlib import Path
import json

def modpoly_equal(a,b,p):
    dif=[a.get(j,0)-b.get(j,0) for j in range(p)]
    return len(set(dif))==1  # Phi_p=1+...+x^(p-1)

def shifted(c,k,p):
    return Counter({(j+k)%p:n for j,n in c.items()})

# Each count is an exact polynomial identity at a primitive pth root.
ratio_checks=0; row_checks=0
for p in (5,7,11,13,17,19,23):
    for a in range(1,p):
        G=[Counter((3*a*j*j+b*j)%p for j in range(p)) for b in range(p)]
        inv=pow(12*a,-1,p)
        for b in range(p):
            for k in range(p):
                assert modpoly_equal(G[(b+k)%p],shifted(G[b],-((b+k)**2-b*b)*inv,p),p)
                ratio_checks+=1
    for j,k in product(range((p+1)//2),repeat=2):
        c=Counter((6*(j*j-k*k)*t)%p for t in range(p))
        target=Counter({0:p}) if j==k else Counter()
        assert modpoly_equal(c,target,p)
        row_checks+=1

# Rational intervals for cos(2 pi m/p). Machin formula and alternating
# Taylor bounds, including explicit remainder, not floating-point signs.
def atan_bounds(q,n=36):
    a=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
a,b=atan_bounds(5); c,e=atan_bounds(239)
pi_lo,pi_hi=16*a-4*e,16*b-4*c

def cos_bounds(x,n=32):
    # Taylor even-degree partial sum; rigorous Lagrange remainder.
    from math import factorial
    s=sum(((-1)**j*x**(2*j)/factorial(2*j) for j in range(n)),F(0))
    err=x**(2*n)/factorial(2*n)
    return s-err,s+err

def cosmod(m,p):
    m=min(m%p,(-m)%p)
    # cos decreasing on [0,pi], use pi enclosure
    lo,_=cos_bounds(F(2*m,p)*pi_hi)
    _,hi=cos_bounds(F(2*m,p)*pi_lo)
    return lo,hi

def K(p,k,sign):
    vals=[cosmod(k*a+sign*k*k*pow(6*a,-1,p),p) for a in range(1,p)]
    return sum(x[0] for x in vals),sum(x[1] for x in vals)

def sq_upper(lo,hi):return max(lo*lo,hi*hi)
small=[]
for p in (5,7,11):
    for k in range(1,(p+1)//2):
        pl,ph=K(p,k,1); ml,mh=K(p,k,-1)
        al=F(p-5,4)+(pl+ml)/8; ah=F(p-5,4)+(ph+mh)/8
        bl=F(p+1,4)+(pl+ml)/8; bh=F(p+1,4)+(ph+mh)/8
        cl=(ml-ph)/8;ch=(mh-pl)/8
        detlo=al*bl-sq_upper(cl,ch)
        # p=7 and 11 all blocks positive; p=5 classification not needed.
        if p>=7:assert al>0 and bl>0 and detlo>0
        if p==5:
            # rigorous negative determinant for at least one k, checked below
            minsq=F(0) if cl<=0<=ch else min(cl*cl,ch*ch)
            det_hi=max(al*bl,al*bh,ah*bl,ah*bh)-minsq
        else:det_hi=None
        small.append(dict(p=p,k=k,positive=(al>0 and bl>0 and detlo>0),negative_det=(det_hi is not None and det_hi<0)))
assert any(x['p']==5 and x['negative_det'] for x in small)
# Exact symbolic rational verification of the stronger skew-part bound
# for the canonical rank-one idempotent with real w and delta=w^2.
# delta= w^2, K has two opposite eigenvalues +/- w/2.
# Test trace(K^2)=delta/2 and H^2=(1+delta/2) in Q(i),
# using the real 2x2 skew matrix A=(Q-Q^T)/2, K=A/i.
ghost_checks=0
for u,v in product(range(-6,7),range(1,8)):
    w=F(u,v); delta=w*w
    H=[[F(1),w/2],[w/2,F(0)]]; A=[[F(0),w/2],[-w/2,F(0)]]
    trH2=sum(H[i][j]*H[j][i] for i,j in product(range(2),repeat=2))
    trK2=-sum(A[i][j]*A[j][i] for i,j in product(range(2),repeat=2))
    assert trH2==1+delta/2 and trK2==delta/2
    assert -4*(A[0][1]*A[1][0])==delta
    ghost_checks+=1
# Evaluate homogeneous quartic residual and its real gradient directly,
# with exact complex-pair arithmetic. Normalization is handled by N^4.
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,c):return (a[0]*c,a[1]*c)
def Pgrad(x):
    d=len(x)//2; N=sum(t*t for t in x); P=F(0); grad=[F(0)]*(2*d)
    for a,b in product(range(d),repeat=2):
        C=(F(0),F(0)); dC=[(F(0),F(0))]*(2*d)
        for j in range(d):
            ids=(j,(j+a)%d,(j+b)%d,(j+a+b)%d); signs=(1,-1,-1,1)
            fs=[(x[k],s*x[d+k]) for k,s in zip(ids,signs)]
            prod=(F(1),F(0))
            for f in fs:prod=mul(prod,f)
            C=add(C,prod)
            for l,(k,s) in enumerate(zip(ids,signs)):
                t=(F(1),F(0))
                for m,f in enumerate(fs):
                    if m!=l:t=mul(t,f)
                dC[k]=add(dC[k],t);dC[d+k]=add(dC[d+k],mul(t,(F(0),F(s))))
        target=int(a==0)+int(b==0)
        R=add(scale(C,d+1),(-target*N*N,F(0)))
        P+=R[0]**2+R[1]**2
        for i in range(2*d):
            r=add(scale(dC[i],d+1),(-4*target*N*x[i],F(0)))
            grad[i]+=2*(R[0]*r[0]+R[1]*r[1])
    assert sum(a*b for a,b in zip(x,grad))==8*P
    return P,grad,N

grad_checks=0
for d in range(2,8):
    L=64*2048*d**6
    for j in range(3):
        x=[F((i*i+3*j*i+2*j+1)%11-5) for i in range(2*d)]
        P,grad,N=Pgrad(x)
        u=[g-8*P*v/N for g,v in zip(grad,x)]
        assert sum(a*b for a,b in zip(x,u))==0
        y=[v-w/(L*N**3) for v,w in zip(x,u)]
        P1,_,N1=Pgrad(y)
        assert P/N**4-P1/N1**4 >= sum(w*w for w in u)/(4*L*N**7)
        grad_checks+=1
record={'normalized_gradient_exact':grad_checks,'gauss_ratio_exact':ratio_checks,'row_orthogonality_exact':row_checks,'small_prime_hessian_rational_interval':small,'canonical_ghost_exact':ghost_checks,'universal_existence':'NOT CLOSED','scope':'Finite regression only; analytic proofs in Main R23.'}
path=Path(__file__).resolve().parents[1]/'certificates/r23_exact.json';path.write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps(record,indent=2))
