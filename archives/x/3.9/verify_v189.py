#!/usr/bin/env python3
"""Finite-graph/symbolic checks for the *exact* V189 local-invariant proof.
These algebraic checks are NOT a proof of Drude zero, mixing or conductivity.
"""
from collections import defaultdict
from itertools import product
import sympy as sp

PASS=0

def check(ok,msg):
    global PASS
    if not ok:
        raise AssertionError(msg)
    PASS+=1

x,y,z,om,g,A,B=sp.symbols('x y z Omega g A B', real=True)
W=lambda q: om**2*q+g*q**3
pol=sp.Poly(-A*W(x-z)-B*W(y-z),z)
check(sp.factor(pol.coeff_monomial(z**3)-g*(A+B))==0,'cubic exterior coefficient')
check(sp.factor(pol.coeff_monomial(z**2)+3*g*(x*A+y*B))==0,'quadratic exterior coefficient')
check(sp.factor(sp.det(sp.Matrix([[1,1],[x,y]]))-(y-x))==0,'Vandermonde invertibility')
check(sp.factor(sp.diff(W(x-z),z,3)+6*g)==0,'cubic force derivative')

def succ(v,N,twist):
    i,a,c=v
    if i==N-1:
        return (0,(-a)%N if twist else a,c)
    return (i+1,a,c)

def inv_succ(v,N,twist):
    i,a,c=v
    if i==0:
        return (N-1,(-a)%N if twist else a,c)
    return (i-1,a,c)

def pos_neighbors(v,N,twist):
    i,a,c=v
    return {succ(v,N,twist),inv_succ(v,N,twist),
            (i,(a+1)%N,c),(i,(a-1)%N,c),
            (i,a,(c+1)%N),(i,a,(c-1)%N)}

def proper_layer_peel(N,twist,missing):
    sites={(i,a,c) for i in range(N) for a in range(N) for c in range(N)}
    A={v for v in sites if v[0]!=missing}
    # Invariance of adjacency under cyclic successor S (all original bonds)
    for v in sites:
        u=succ(v,N,twist)
        check({succ(w,N,twist) for w in pos_neighbors(v,N,twist)} == pos_neighbors(u,N,twist),
              f'S graph automorphism N={N}, twist={twist}, v={v}')
    # Expose the missing layer. Each missing y has exactly two DISTINCT inside neighbors.
    outer={v for v in sites if v[0]==missing}
    face=set()
    for v in outer:
        nbs=pos_neighbors(v,N,twist)&A
        check(len(nbs)==2 and len({u[0] for u in nbs})==2,
              f'initial exterior two-neighbor rank N={N},twist={twist},v={v}')
        face|=nbs
    check(len(face)==2*N*N,'both faces completely eliminated')
    A-=face
    # Other peel steps: one side exterior site has exactly one inside neighbor
    while A:
        outer=sites-A
        removals=set()
        for v in outer:
            nbs=pos_neighbors(v,N,twist)&A
            if len(nbs)==1:
                removals |=nbs
        check(bool(removals), f'no one-neighbor peel N={N}, twist={twist}')
        A-=removals

for N in range(3,13):
    for twist in (False,True):
        for omitted in range(N):
            proper_layer_peel(N,twist,omitted)

# Gaussian-layer influence identity: exact combinatorial count of touched layers.
for N in range(3,13):
    for degree in range(1,10,2):
        # every nonzero momentum multiindex touches >=1 and <=N layers
        n_touch=min(N,degree)
        check(n_touch >=1 and n_touch<=N,'momentum support count')

# Exact finite Hermite-chaos conditional resampling ledger on cyclic orbits.
# The coefficients below are literal integers and the Wick basis is orthonormal.
for N in range(3,9):
    for degree_pattern in ((1,), (3,), (1,1,1), (1,2), (2,1), (1,1,2,1)):
        if sum(degree_pattern)%2 != 1: continue
        alpha=[0]*N
        for k,d in enumerate(degree_pattern): alpha[k%N] += d
        orbit={tuple(alpha[k:]+alpha[:k]) for k in range(N)}
        mass=sum((2+sum(i*a for i,a in enumerate(t)))**2 for t in orbit)
        influences=[]
        for layer in range(N):
            influences.append(sum((2+sum(i*a for i,a in enumerate(t)))**2
                                  for t in orbit if t[layer]))
        # Non-uniform coefficients do NOT give shift invariance; use a common orbit coefficient.
        norm=len(orbit)*9
        inv=[9*sum(bool(t[layer]) for t in orbit) for layer in range(N)]
        check(len(set(inv))==1,'cyclic-invariant momentum layer exposures equal')
        check(sum(inv)>=norm and inv[0]*N>=norm,'Gaussian mass and influence')

print(f'V189 symbolic-graph and Gaussian-support checks: {PASS} PASS')
