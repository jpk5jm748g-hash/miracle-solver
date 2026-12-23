#!/usr/bin/env python3
"""V190 independent algebra and actual-graph checks.
Finite checks only: they do NOT establish D_g=0 or Fourier's law.
"""
from collections import deque
from fractions import Fraction
from itertools import product
import json
import sympy as sp

checks=0

def verify(expr, name):
    global checks
    if not bool(expr):
        raise AssertionError(name)
    checks+=1

z, Om, g=sp.symbols('z Omega g',real=True)
W=lambda t: Om**2*t+g*t**3

# The literal external-coordinate polynomial and its top coefficients.
for d in range(1,7):
    q=sp.symbols(f'q0:{d}', real=True)
    a=sp.symbols(f'a0:{d}', real=True)
    expr=-sum(W(q[i]-z)*a[i] for i in range(d))
    poly=sp.Poly(expr,z)
    verify(sp.simplify(poly.coeff_monomial(z**3)-g*sum(a))==0,f'z3 d={d}')
    verify(sp.simplify(poly.coeff_monomial(z**2)+3*g*sum(q[i]*a[i] for i in range(d)))==0,f'z2 d={d}')
    verify(sp.simplify(poly.coeff_monomial(z)-(3*g*sum(q[i]**2*a[i] for i in range(d))+Om**2*sum(a)))==0,f'z1 d={d}')

# Differential operator commutators via their coordinate vector-field coefficients.
# L=sum p_i d_qi - G_i(q) d_pi, where G is arbitrary and independent of p.
for d in range(1,7):
    q=sp.symbols(f'q0:{d}',real=True)
    p=sp.symbols(f'p0:{d}',real=True)
    G=sp.symbols(f'G0:{d}',real=True)
    vars=list(q)+list(p)
    L=list(p)+[-h for h in G]
    X2=[sp.Integer(0)]*d+[v**2 for v in q]
    def bracket(A,B):
        return [sp.expand(sum(A[j]*sp.diff(B[i],vars[j])-B[j]*sp.diff(A[i],vars[j])
                              for j in range(len(vars)))) for i in range(len(vars))]
    Y=bracket(X2,L)
    expected=list(qi**2 for qi in q)+[-2*q[i]*p[i] for i in range(d)]
    verify(all(sp.expand(Y[i]-expected[i])==0 for i in range(2*d)),f'[X2,L] d={d}')
    for m in range(0,11):
        Xm=[sp.Integer(0)]*d+[qi**m for qi in q]
        comm=bracket(Y,Xm)
        exp=[sp.Integer(0)]*d+[(m+2)*qi**(m+1) for qi in q]
        verify(all(sp.expand(comm[i]-exp[i])==0 for i in range(2*d)),f'[Y,X{m}] d={d}')

# Actual original graph edges, graph degree, graph connectivity and no duplicate neighbors.
def succ(v,N,tw):
    i,a,c=v
    return (0,(-a)%N,c) if i==N-1 and tw else ((i+1)%N,a,c)
def pred(v,N,tw):
    i,a,c=v
    return (N-1,(-a)%N,c) if i==0 and tw else ((i-1)%N,a,c)
def nbrs(v,N,tw):
    i,a,c=v
    return {succ(v,N,tw),pred(v,N,tw),(i,(a+1)%N,c),(i,(a-1)%N,c),
            (i,a,(c+1)%N),(i,a,(c-1)%N)}
for N in range(3,11):
    for tw in (False,True):
        sites=[(i,a,c) for i,a,c in product(range(N),repeat=3)]
        allsites=set(sites)
        for v in sites:
            neigh=nbrs(v,N,tw)
            verify(len(neigh)==6 and v not in neigh and neigh<=allsites,
                   f'valid 3D-neighbor graph: N={N},tw={tw},v={v}')
            verify(all(v in nbrs(u,N,tw) for u in neigh),f'symmetric edge: {v}')
        seen={sites[0]}; queue=deque([sites[0]])
        while queue:
            v=queue.popleft()
            for u in nbrs(v,N,tw):
                if u not in seen:
                    seen.add(u);queue.append(u)
        verify(len(seen)==len(allsites),f'graph connected N={N},tw={tw}')

# Genuine harmonic counterexample on both original graphs: a sine longitudinal mode
# has zero amplitude on an entire layer when g=0, including across the twist seam.
import math
for N in range(3,11):
    omega2=1.0 + 4.0*0.37**2*math.sin(math.pi/N)**2
    for tw in (False,True):
        for v in product(range(N),repeat=3):
            u=lambda w:math.sin(2*math.pi*w[0]/N)
            lap=6*u(v)-sum(u(w) for w in nbrs(v,N,tw))
            verify(abs(lap-4*math.sin(math.pi/N)**2*u(v))<5e-12,
                   f'harmonic eigenmode N={N},tw={tw},v={v}')
            if v[0]==0:
                verify(abs(u(v))<1e-12,f'harmonic missing momentum site {v}')

# Exact rational Vandermonde invertibility for six or fewer generic neighbors.
for d in range(1,7):
    for seed in range(1,13):
        values=[Fraction(seed+7*i+i*i, 5) for i in range(d)]
        verify(len(set(values))==d,f'distinct coord assignment d={d},seed={seed}')
        M=sp.Matrix([[sp.Rational(values[i].numerator,values[i].denominator)**k
                      for i in range(d)] for k in range(d)])
        product_diffs=sp.prod(sp.Rational(values[j].numerator,values[j].denominator)-sp.Rational(values[i].numerator,values[i].denominator)
                              for i in range(d) for j in range(i+1,d))
        verify(sp.factor(M.det()-product_diffs)==0,f'exact Vandermonde determinant d={d},seed={seed}')

info={
 'version':'V190',
 'date_kst':'2026-11-19',
 'checks_passed':checks,
 'graph_N_range':[3,10],
 'topologies':['periodic_T3','reflected_Mobius'],
 'commutator_orders_tested':[0,10],
 'claim_scope':'L2 Koopman eigenfunctions with a missing momentum at one site, finite connected quartic graphs',
 'bulk_Dg_zero_proved':False,
 'finite_positive_DC_proved':False,
 'N2_Fourier_law_proved':False,
 'note':'Finite symbolic and graph checks corroborate exact proofs; they are not asymptotic dynamics or ergodicity checks.'
}
with open('V190_VERIFICATION.json','w') as f:json.dump(info,f,indent=2)
print('V190 algebra/graph checks:',checks,'PASS')
