#!/usr/bin/env python3
"""Exact regressions for the all-dimensional cyclic Gram identity, d=2,...,12.
The proof is symbolic for arbitrary d; the finite tests are not existence tests.
All arithmetic below is rational/cyclotomic. No floating point.
"""
import json
from math import gcd,lcm
from pathlib import Path
from sympy import QQ, Symbol, cyclotomic_poly
from sympy.polys.rings import ring
R,z=ring('z',QQ)
x=Symbol('x')
results=[]
for d in range(2,13):
    m=lcm(d,4); f=R.from_expr(cyclotomic_poly(m,x).subs(x,Symbol('z')))
    def red(y): return R(y).rem(f)
    zs=[red(z**j) for j in range(m)]
    def conj(y): return red(sum(c*zs[(-k[0])%m] for k,c in y.items()))
    def abs2(y): return red(y*conj(y))
    # Fixed non-uniform Gaussian-integer amplitudes; normalization via N^2.
    a=[(j*j+2*j+1)+zs[m//4]*((j**3+3*j+2)%7-3) for j in range(d)]
    N=red(sum(abs2(y) for y in a)); N2=red(N*N)
    def C(p,k):
        return red(sum(a[j]*conj(a[(j+p)%d])*conj(a[(j+k)%d])*a[(j+p+k)%d] for j in range(d)))
    c={(p,k):C(p,k) for p in range(d) for k in range(d)}
    E={(p,k):red((d+1)*c[p,k]-N2*(int(p==0)+int(k==0))) for p,k in c}
    Cnorm=red(sum(abs2(y) for y in E.values()))
    Vscaled=R.zero
    for p in range(d):
        for q in range(d):
            F=red(sum(conj(a[(j+p)%d])*a[j]*zs[(m//d*q*j)%m] for j in range(d)))
            h=red((d+1)*abs2(F)-N2*(d+1 if p==q==0 else 1))
            assert h==red(sum(E[p,k]*zs[(-m//d*q*k)%m] for k in range(d)))
            Vscaled+=abs2(h)
    assert red(Vscaled-d*Cnorm)==0
    g=gcd(d,2); Gnorm=R.zero
    for e in range(g):
        for j in range(d):
            for k in range(d):
                G=red(sum(a[(j+t)%d]*a[(e-j+t)%d]*conj(a[(k+t)%d])*conj(a[(e-k+t)%d]) for t in range(d)))
                assert G==c[(k-j)%d,(e-j-k)%d]
                err=red((d+1)*G-N2*(int(j==k)+int(j==(e-k)%d)))
                Gnorm+=abs2(err)
    assert red(Vscaled-(d//g)*Gnorm)==0
    results.append({'d':d,'blocks':g,'entries_checked':g*d*d,'DFT_entries_checked':d*d,'parseval_identity':'PASS','block_identity':'PASS'})
out=Path(__file__).resolve().parents[1]/'certificates'/'r18_cyclic_blocks_exact.json'
out.write_text(json.dumps({'scope':'finite exact regression only; all-d identity is analytically proved','tests':results},indent=2)+'\n')
print(json.dumps(results,indent=2))
