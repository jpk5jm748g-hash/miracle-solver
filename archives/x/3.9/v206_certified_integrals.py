#!/usr/bin/env python3
"""Rational integration primitives for coercive polynomial Gibbs densities.
The caller must prove B(z)>=c*||z||^2 and B>=0 globally.
No heuristic floating point operations in certified bounds.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

def exp_neg(x, order):
    """Return rational enclosure of exp(-x), x>=0 via inverse positive series."""
    x=Q(x); assert x>=0 and order>=0
    term=s=Q(1)
    for k in range(1,order+1):
        term*=x/k; s+=term
    nxt=term*x/(order+1)
    ratio=x/(order+2)
    if ratio>=1: return Q(0),1/s
    return 1/(s+nxt/(1-ratio)),1/s

def mul(I,J):
    z=[x*y for x in I for y in J]; return min(z),max(z)

def power_interval(a,b,k):
    if k==0:return Q(1),Q(1)
    v=(a**k,b**k)
    return (min(Q(0),*v) if a<=0<=b else min(v),max(v)) if k%2==0 else v

def polynomial_range(P,box):
    lo=hi=Q(0)
    for alpha,p in P.items():
        r=(Q(p),Q(p))
        for (a,b),k in zip(box,alpha): r=mul(r,power_interval(a,b,k))
        lo+=r[0];hi+=r[1]
    return lo,hi

def tail(P,c,R,order):
    """Absolute integral bound outside [-R,R]^d."""
    c,R=Q(c),Q(R); assert c>0 and R>=1
    v=sum(abs(p)*prod(2*(1+Q(factorial(k))*(2/c)**(k+1)) for k in alpha) for alpha,p in P.items())
    return exp_neg(c*R*R/2,order)[1]*v

def raw_integral(P,B,c,R,n,order):
    d=len(next(iter(B))); R=Q(R); c=Q(c)
    assert n>=1 and all(len(a)==d for a in P) and R>=1
    h=2*R/n; lo=hi=Q(0)
    for cell in product(range(n),repeat=d):
        box=[(-R+i*h,-R+(i+1)*h) for i in cell]
        p=polynomial_range(P,box); bl,bh=polynomial_range(B,box)
        bl=max(Q(0),bl); assert bh>=bl
        w=(exp_neg(bh,order)[0],exp_neg(bl,order)[1])
        a,b=mul(p,w); lo+=a*h**d;hi+=b*h**d
    error=tail(P,c,R,order)
    return lo-error,hi+error

def normalized_integral(P,B,c,R,n,order):
    d=len(next(iter(B))); one={(0,)*d:Q(1)}
    a,b=raw_integral(P,B,c,R,n,order); l,u=raw_integral(one,B,c,R,n,order)
    if l<=0: raise ValueError('Refine denominator enclosure')
    return mul((a,b),(1/u,1/l))

if __name__=='__main__':
    # Sanity regression only; actual 27-site certificates are in verify_v206.py.
    B={(2,):Q(1),(4,):Q(1,4)}; P={(2,):Q(1)}
    I=normalized_integral(P,B,Q(1),6,96,64)
    J=normalized_integral(P,B,Q(1),8,256,128)
    assert max(I[0],J[0])<=min(I[1],J[1])
    assert J[0]>0 and J[1]<1 and J[1]-J[0]<I[1]-I[0]
    assert power_interval(Q(-2),Q(3),2)==(0,9)
    assert power_interval(Q(-2),Q(-1),3)==(-8,-1)
    print('PASS: 1D quartic rational integral refinement; interval widths:',float(I[1]-I[0]),float(J[1]-J[0]))
