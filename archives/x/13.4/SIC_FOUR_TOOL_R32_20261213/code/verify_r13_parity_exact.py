#!/usr/bin/env python3
"""R13: purely exact parity-phase cubic identities and d=3 SIC overlaps.

General-d formulas are proved symbolically in the manuscript; this script
verifies the symbolic Laurent identities and finite exact test instances.
Only integer/rational arithmetic is used, with no floating tolerances.
"""
import json
from fractions import Fraction
from pathlib import Path
import sympy as sp
import numpy as np

z, d = sp.symbols('z d', nonzero=True)
s = (z + z**(-1))/2
x, y = z-1, z**(-1)-1
base = -6*d*(x+y)+3*d*(x*x+y*y)
order3 = base+d*(x**3+y**3)
assert sp.factor(base-12*d*(1-s)**2) == 0
assert sp.factor(order3-8*d*(1-s)**2*(2+s)) == 0

# The exact closed expression for the parity cubic gap.
parity_gap = (d-1)*(d-2)/d**2 + 2*(d-1)/(d**2*sp.sqrt(d+1))
cubic0 = -2*d*(d*d-1)
B3 = (3*d-2)/d**2+cubic0/(d**3*(d+1)**sp.Rational(3,2))
assert sp.simplify(1-B3-parity_gap) == 0

# Exact Gaussian-integer matrix tests: A=(dR-I)+(z-1)X^p+(z^{-1}-1)X^{-p}.
def shift(n,p):
    a=np.zeros((n,n),dtype=np.int64)
    for j in range(n): a[(j+p)%n,j]=1
    return a

def exact_trace3(n,p,re,im):
    I=np.eye(n,dtype=np.int64)
    R=np.zeros((n,n),dtype=np.int64)
    for j in range(n):R[-j%n,j]=1
    W=shift(n,p)
    Wt=W.T
    Ar=n*R-I+(re-1)*(W+Wt)
    Ai=im*(W-Wt)
    r2=Ar@Ar-Ai@Ai
    i2=Ar@Ai+Ai@Ar
    real=r2@Ar-i2@Ai
    imag=r2@Ai+i2@Ar
    assert np.trace(imag)==0
    assert np.array_equal(Ar,Ar.T)
    assert np.array_equal(Ai,-Ai.T)
    assert np.trace(Ar)==0
    assert np.trace(r2)==n*(n*n-1)
    return int(np.trace(real))

tests=[]
for n,p in [(3,1),(5,1),(7,1),(9,1),(9,3),(15,5)]:
    t3= (3*p)%n==0
    f0=-2*n*(n*n-1)
    vals=[]
    for re,im,c in [(1,0,1),(0,1,0),(-1,0,-1),(0,-1,0)]:
        predicted =f0+(8*n*(1-c)**2*(2+c) if t3 else 12*n*(1-c)**2)
        got=exact_trace3(n,p,re,im)
        assert got==predicted,(n,p,re,im,got,predicted)
        vals.append(dict(z=[re,im],trace_cubic=got))
    tests.append(dict(d=n,g=[p,0],order_three=t3,phases=vals))

# Full 3-dimensional exact cyclic fiducial and all eight overlap squares.
v=[2,-1,-1]
assert sum(k*k for k in v)==6
pow_w=[(1,0),(0,1),(-1,-1)] # omega^2+omega+1=0
overs=[]
for p in range(3):
    for q in range(3):
        if (p,q)==(0,0): continue
        a=b=0
        for j in range(3):
            t=v[(j+p)%3]*v[j]
            aa,bb=pow_w[(q*j)%3]
            a+=t*aa; b+=t*bb
        assert a*a-a*b+b*b==9,(p,q,a,b)
        overs.append(dict(label=[p,q],unnormalized_overlap=[a,b],norm_squared='1/4'))
assert len(overs)==8
projector_numerator=[[4,-2,-2],[-2,1,1],[-2,1,1]]
P=sp.Matrix(projector_numerator)/6
assert P**2==P and sp.trace(P)==1
X=sp.Matrix([[int((r-c)%3==1) for c in range(3)] for r in range(3)])
R=sp.Matrix([[int((r+c)%3==0) for c in range(3)] for r in range(3)])
assert 6*P == sp.eye(3)+3*R-2*(X+X.T)
assert sp.simplify(parity_gap.subs(d,3)-sp.Rational(4,9))==0
assert sp.simplify(parity_gap.subs(d,5)-48/(25*6**sp.Rational(3,2)) - sp.Rational(12,25))==0

out={
 'status':'EXACT_PASS',
 'symbolic_generic_parity_phase_formula': 'PASS',
 'symbolic_order_three_formula':'PASS',
 'symbolic_parity_gap_formula':'PASS',
 'integer_matrix_test_cases':tests,
 'd3_projector_numerator_over_6':projector_numerator,
 'd3_wh_overlaps':overs,
 'd3_trace3_at_pi':48,
 'd3_sic_closed':True,
 'global_all_dimensions_sic_closed':False,
 'notes':'The global all-odd-d identity is proved by Weyl trace relations in the paper; finite matrix tests are not substituted for that proof.'
}
folder=Path(__file__).resolve().parents[1]
p=(folder/'certificates'/'r13_parity_exact.json')
p.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(f'R13 EXACT PASS: {len(tests)} integer-matrix cases (24 phase checks), eight d3 overlaps, symbolic formulas.')
print('certificate:',p)
