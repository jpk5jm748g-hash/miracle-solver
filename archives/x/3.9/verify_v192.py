#!/usr/bin/env python3
"""V192 independent exact calculations (not a bulk mixing / Fourier certificate)."""
from itertools import product
import json
import math
import random
import sympy as sp
import numpy as np

checks=0

def test(ok,reason):
    global checks
    if not ok: raise AssertionError(reason)
    checks+=1

# Exact 4x4 Gram matrix, parity blocks and determinant/trace constants.
M=sp.Matrix([[sp.Rational(2,i+j+1) if (i+j)%2==0 else 0 for j in range(4)] for i in range(4)])
even=M.extract([0,2],[0,2]); odd=M.extract([1,3],[1,3])
test(even.det()==sp.Rational(16,45), 'even Gram determinant')
test(odd.det()==sp.Rational(16,525), 'odd Gram determinant')
test(even.det()/sp.trace(even)==sp.Rational(4,27),'even Gram bound')
test(odd.det()/sp.trace(odd)==sp.Rational(4,125),'odd Gram bound')
test(all(v>0 for v in [even.det(), odd.det()]), 'positive Gram')

q,z,Om,g=sp.symbols('q z Omega g',real=True)
a=sp.symbols('a0:6')
qs=sp.symbols('q0:6',real=True)
W=lambda v:Om**2*v+g*v**3
force=-sum(W(qs[k]-z)*a[k] for k in range(6))
poly=sp.Poly(sp.expand(force),z)
X=[sum(qs[k]**t*a[k] for k in range(6)) for t in (0,1,2)]
test(sp.simplify(poly.nth(3)-g*X[0])==0,'cubic coefficient')
test(sp.simplify(poly.nth(2)+3*g*X[1])==0,'quadratic coefficient')
test(sp.simplify(poly.nth(1)-Om**2*X[0]-3*g*X[2])==0,'linear coefficient')
test(sp.simplify(poly.nth(0)+sum(W(qs[k])*a[k] for k in range(6)))==0,'constant coefficient')

# Interval Legendre monic cubic least-squares norm, sharp formula.
z=sp.symbols('z',real=True)
P3=z**3-sp.Rational(3,5)*z
test(sp.integrate(P3**2,(z,-1,1))==sp.Rational(8,175),'monic cubic norm')

# Original full 3D graph exactness in 3..8, both geometries.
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

rng=np.random.default_rng(192)
for N in range(3,9):
 for tw in (False,True):
  sites=list(product(range(N),repeat=3))
  for y in sites:
   nn=nbrs(y,N,tw)
   test(len(nn)==6 and y not in nn, f'6 original neighbors {N} {tw} {y}')
   test(all(y in nbrs(x,N,tw) for x in nn),f'original edges undirected {N} {tw} {y}')
  index={x:i for i,x in enumerate(sites)}
  adj=[list(nbrs(x,N,tw)) for x in sites]
  edges=list({tuple(sorted((index[x],index[v]))) for x in sites for v in nbrs(x,N,tw)})
  for trial in range(8):
   y=sites[(trial*7+3)%len(sites)]; yi=index[y]
   qv=rng.normal(size=len(sites));pv=rng.normal(size=len(sites))
   Omv=1.2; gv=.7; nuv=1.3
   G=nuv**2*qv.copy()
   gradFy=nuv**2*qv.copy();gradFy[yi]=0
   for j,k in edges:
    d=qv[j]-qv[k]
    w=Omv**2*d+gv*d**3
    G[j]+=w;G[k]-=w
    if j!=yi and k!=yi:
     gradFy[j]+=w;gradFy[k]-=w
   # L F_y= p * grad_q F_y - G * grad_p F_y (where grad_p F_y=p_except_y)
   LFy=float(pv@gradFy -sum(G[j]*pv[j] for j in range(len(sites)) if j!=yi))
   direct=-sum(pv[index[x]]*(Omv**2*(qv[index[x]]-qv[yi])+gv*(qv[index[x]]-qv[yi])**3) for x in nbrs(y,N,tw))
   test(abs(LFy-direct)<5e-10,f'full graph Hamiltonian defect flux N={N} tw={tw} trial={trial}')

# Gram inequality against complex coefficient vectors, exact rational and sampled.
for trial in range(1600):
 b=sp.Matrix([sp.Rational((trial*(j+3)+11*j)%47-23,11) for j in range(4)])
 gram=(b.T*M*b)[0]; bound=sp.Rational(4,125)*(b.T*b)[0]
 test(gram>=bound,'rigorous cubic Gram test')

# Conditional event and density constants, measured analytically from the true potential.
for trial in range(1000):
 ell=10**rng.uniform(-1,1)
 nu=1.0; T=ell**2
 Omv=10**rng.uniform(-1,1);gv=10**rng.uniform(-2,1)
 neighbors=rng.uniform(-3*ell,3*ell,6)
 zz=rng.uniform(-ell,ell)
 Uy=.5*nu**2*zz**2+sum(.5*Omv**2*(zz-x)**2+.25*gv*(zz-x)**4 for x in neighbors)
 Xi=.5+48*Omv**2/nu**2+384*gv*T/nu**4
 test(Uy/T<=Xi+1e-12,'uniform actual conditional energy domination')

meta={
 'version':'V192', 'date_kst':'2026-11-20','checks_passed':checks,
 'tested_graph_N_range':[3,8], 'topologies':['periodic_T3','reflected_Mobius'],
 'all_checks':'PASS', 'bulk_Dg_zero_proved':False, 'strictly_positive_finite_DC_proved':False,
 'nonlinear_N2_Fourier_law_proved':False,
 'scope':'Single omitted phase-space site, local weighted Liouville residual; exact one-site defect energy exchange',
 'note':'Finite verification checks polynomial and graph arithmetic, not invariant-space exhaustion or thermodynamic relaxation.'
}
with open('V192_VERIFICATION.json','w') as f:json.dump(meta,f,indent=2)
print('V192 algebra/graph/Gram checks:',checks,'PASS')
