#!/usr/bin/env python3
"""Exact real-number-field homogeneous SIC certificate and exhaustive search.
No floating-point tests. The all-d termination proof uses the external WH theorem
cited in Main R26 and the real closed field transfer theorem. This program does
not run Lean or verify the cited theorem. Search is intentionally impractical.
"""
from itertools import product, count
from math import gcd
from functools import reduce
from pathlib import Path
import argparse, json
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ

x=sp.Symbol('x')
R,t=ring('t',QQ)
ROOT=Path(__file__).resolve().parents[1]

def make_field(f):
    f=sp.Poly.from_list(list(reversed(f)),x,domain=sp.QQ)
    if f.degree()<1 or not f.is_irreducible or f.count_roots(-sp.oo,sp.oo)<1:
        return None
    return sum((QQ.from_sympy(c)*t**j for (j,),c in f.terms()),R.zero)

def verify_in_field(mod,d,coords):
    """coords: 2d real polynomials (x_0,...,x_{d-1},y_0,...,y_{d-1})."""
    rem=lambda p:R(p).rem([mod])
    a=[rem(sum((QQ(v)*t**j for j,v in enumerate(c)),R.zero)) for c in coords]
    assert len(a)==2*d
    if not any(a): return None
    z=list(zip(a[:d],a[d:]))
    def mul(u,v):return rem(u[0]*v[0]-u[1]*v[1]),rem(u[0]*v[1]+u[1]*v[0])
    def star(u):return u[0],-u[1]
    N=rem(sum((u*u+v*v for u,v in z),R.zero)); N2=rem(N*N)
    # A nonzero coordinate in the field remains nonzero at every real embedding.
    # Hence the squared norm N is positive there.
    assert N!=0
    rows=[]
    for p,k in product(range(d),repeat=2):
        c0,c1=R.zero,R.zero
        for j in range(d):
            u,v=mul(mul(z[j],star(z[(j+p)%d])),mul(star(z[(j+k)%d]),z[(j+p+k)%d]))
            c0+=u;c1+=v
        if rem((d+1)*c0-(int(p==0)+int(k==0))*N2)!=0 or rem(c1)!=0:return None
        rows.append([p,k])
    return {'dimension':d,'coordinates':coords,'norm_polynomial':str(N),'quartic_equalities':len(rows)}

def verify(f,d,coords):
    mod=make_field(f)
    if mod is None:return None
    result=verify_in_field(mod,d,coords)
    if result is not None:result['field_polynomial_ascending']=f
    return result

def bounded_search(d,mod,f,h):
    # Multiplying all coordinates by a common nonzero integer is harmless.
    vals=list(product(range(-h,h+1),repeat=mod.degree()))
    for j,coords in enumerate(product(vals,repeat=2*d),1):
        result=verify_in_field(mod,d,coords)
        if result is not None:
            result.update(field_polynomial_ascending=f,tuples_checked=j)
            return result
    return None

def search(d,max_height=None):
    for h in count(1):
        if max_height is not None and h>max_height:return None
        for m in range(1,h+1):
            for low in product(range(-h,h+1),repeat=m):
                for lead in range(1,h+1):
                    f=(*low,lead)
                    if reduce(gcd,f)!=1:continue
                    mod=make_field(f)
                    if mod is None:continue
                    result=bounded_search(d,mod,f,h)
                    if result is not None:
                        result['height']=h;return result


def regressions():
    # Unnormalized qubit (1,t+it), 2t^2+2t-1=0, and Hesse qutrit.
    # Both real roots of the qubit polynomial give valid normalized SICs.
    f2=(-1,2,2); z2=((1,0),(0,1),(0,0),(0,1))
    a=verify(f2,2,z2);assert a is not None
    b=verify((0,1),3,((0,),(1,),(-1,),(0,),(0,),(0,)));assert b is not None
    c=bounded_search(3,make_field((0,1)),(0,1),1);assert c is not None
    assert verify((0,1),3,((1,),(0,),(0,),(0,),(0,),(0,))) is None
    assert make_field((1,0,1)) is None
    assert make_field((-1,0,1)) is None
    print('PASS: exact qubit and qutrit field certificates (13 cyclic quartic equalities)')
    print(f'PASS: rational qutrit exhaustive search, first witness after {c["tuples_checked"]} tuples')
    print('PASS: invalid fiducial, nonreal field and reducible polynomial rejected')
    record={'qubit':a,'qutrit':b,'qutrit_search':c,'negative_tests':3,'scope':'finite exact regression, not a replay of Lean or arbitrary-dimensional search'}
    (ROOT/'certificates'/'r26_exact.json').write_text(json.dumps(record,indent=2)+'\n')
    return record

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--dimension',type=int);ap.add_argument('--max-height',type=int);args=ap.parse_args()
    if args.dimension is None:regressions()
    else:
        assert args.dimension>=2
        ans=search(args.dimension,args.max_height)
        print(json.dumps(ans,indent=2))
