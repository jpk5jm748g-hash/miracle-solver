#!/usr/bin/env python3
"""Exact rank-N repulsion lower comparison in L=0 exchange sectors.
All entries rational after removing common 16*pi^2 angular factor.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,comb
from pathlib import Path
import json
import sympy as s

@lru_cache(None)
def radial(n):
    return tuple(F((-1)**j*comb(n,j+1),factorial(j))*F(4,n)**j for j in range(n))
@lru_cache(None)
def prod(a,b):
    x=radial(a);y=radial(b);p=[F(0)]*(len(x)+len(y)-1)
    for i,v in enumerate(x):
        for j,w in enumerate(y):p[i+j]+=v*w
    return tuple(p),F(2,a)+F(2,b)
@lru_cache(None)
def overlap(a,b):
    p,q=prod(a,b);return sum(v*factorial(i+2)/q**(i+3) for i,v in enumerate(p))
@lru_cache(None)
def half(a,b,c,d):
    # R=x+y >= r=x. angular mean u=(s^3-|t|^3)/(6 R r)
    # multiplied by R²r²: R r [(2x+y)^3-y^3]/6
    p,k=prod(a,b);q,l=prod(c,d);v=F(0)
    # (2x+y)^3-y^3 = 8x^3+12x²y+6xy².
    for i,A in enumerate(p):
        for j,B in enumerate(q):
            for h in range(i+2):
                for m,n,w in [(3,0,F(4,3)),(2,1,F(2)),(1,2,F(1))]:
                    X=h+j+1+m;Y=i+1-h+n
                    v+=A*B*comb(i+1,h)*w*factorial(X)*factorial(Y)/(k+l)**(X+1)/k**(Y+1)
    return v
@lru_cache(None)
def Uterm(a,b,c,d):return half(a,b,c,d)+half(c,d,a,b)
def vectors(N,p):
    x=[]
    if not p:x.append([(1,1,1)])
    x.extend([[(1,n,1),(n,1,(-1)**p)] for n in range(2,N+1)]);return x

def inertia(A):
    # Symmetric congruence with nonzero diagonal pivots. No floating decisions.
    A=[list(map(F,row)) for row in A.tolist()];neg=0; piv=[]
    for i in range(len(A)):
        d=A[i][i];assert d!=0
        piv.append(d);neg+=d<0
        for j in range(i+1,len(A)):
            for k in range(j,len(A)):
                A[j][k]-=A[j][i]*A[k][i]/d;A[k][j]=A[j][k]
    return neg,piv

def run(N,p):
    b=vectors(N,p);n=len(b);S=s.zeros(n);U=s.zeros(n)
    for i in range(n):
        for j in range(i+1):
            S[i,j]=S[j,i]=sum(F(v*w)*overlap(a,c)*overlap(d,e) for a,d,v in b[i] for c,e,w in b[j]);U[i,j]=U[j,i]=sum(F(v*w)*Uterm(a,c,d,e) for a,d,v in b[i] for c,e,w in b[j])
    assert S==s.diag(*S.diagonal());assert inertia(U)[0]==0
    ns=list(range(2,N+1)) if p else list(range(1,N+1));H=s.diag(*[(-2-F(2,k*k))*S[i,i] for i,k in enumerate(ns)])+S*U.inv()*S
    comp=-2-F(2,(N+1)**2)
    # Find largest milli-Hartree beta <= complement with at most one eigenvalue below.
    best=None
    for j in range(-2500, int(comp*1000)+1):
        beta=F(j,1000)
        if beta>comp:continue
        try:nn,piv=inertia(H-beta*S)
        except AssertionError:continue
        if nn<=1:best=(beta,nn,piv)
    beta,nn,piv=best
    print('sector',p,'N',N,'beta',beta,'comp',comp,'neg',nn,flush=True)
    return {'parity':p,'N':N,'beta':str(beta),'complement':str(comp),'negative_pivots':nn,'pivots':list(map(str,piv)),'S':[[str(x) for x in row] for row in S.tolist()],'U':[[str(x) for x in row] for row in U.tolist()]}
if __name__=='__main__':
    out=[run(5,p) for p in (0,1)];Path('sector_r06_results.json').write_text(json.dumps(out,indent=2)+'\n')
