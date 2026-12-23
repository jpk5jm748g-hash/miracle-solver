#!/usr/bin/env python3
"""SIC R12 exact full twisted-convolution certificate.
Independent arithmetic over Q(i,sqrt(5)), no floating-point PASS predicates.
The rational-Cayley input and unsymmetrized Weyl matrices are imported from
R11, whose own complete exact certificate executes on import.
"""
from __future__ import annotations
from fractions import Fraction as F
from pathlib import Path
import json
from verify_r11_exact import (
    D, A, coeff, U, T, l, u,
    ONE, ZERO, add, neg, conj, mul, pow_i, matmul, trace,
)
ROOT = Path(__file__).resolve().parents[1]

# The fourth moment is entirely rational because A is a Hermitian Q(i) matrix.
T4c = trace(matmul(matmul(A,A), matmul(A,A)))
assert T4c[1] == 0
T4 = T4c[0]
Q = (F(12) + T4 / 25) / 256
# Exact residual-squared in Q(sqrt(5)): Q - T/(320 sqrt(5)) = Q - T sqrt(5)/1600.
R2_pair = (Q, -T / 1600)
Delta_pair = (F(3,8), -T / 1600)
# Rational isolators: sqrt(5) lies strictly between l and u.
R2_lo = Q - T/(320*l)
R2_hi = Q - T/(320*u)
Delta_lo = F(3,8) - T/(320*l)
Delta_hi = F(3,8) - T/(320*u)
assert 0 < R2_lo < R2_hi < F(93, 10**12)
assert 0 < Delta_lo < Delta_hi < F(7, 50_000_000_000)
assert Delta_hi**2 < R2_lo
assert R2_hi < F(3,2)*Delta_lo

# Quadratic extension W=Q(i)[sqrt(5)], represented by (x+y sqrt(5)), x,y in Q(i).
def wadd(v,w): return (add(v[0],w[0]),add(v[1],w[1]))
def wneg(v): return (neg(v[0]),neg(v[1]))
def wmul(v,w):
    return (add(mul(v[0],w[0]),mul((F(5),F(0)),mul(v[1],w[1]))),
            add(mul(v[0],w[1]),mul(v[1],w[0])))
def wconj(v): return (conj(v[0]),conj(v[1]))
def wsqabs(v): return wmul(v,wconj(v))
def wscl(v,z): return (mul(v[0],z),mul(v[1],z))
WZERO=(ZERO,ZERO)
b={(0,0):(ONE,ZERO)}
for g,z in coeff.items():
    b[g]=(ZERO,mul(z,(F(1,5),F(0)))) # u_g/sqrt(5) = u_g*sqrt(5)/5
assert len(b)==16
C={}
for p in range(D):
    for q in range(D):
        c=WZERO
        for a in range(D):
            for h in range(D):
                r=(p-a)%D
                s=(q-h)%D
                term=wmul(b[(a,h)],b[(r,s)])
                c=wadd(c,wscl(term,pow_i(h*r)))
        c=wadd(c,wneg(wscl(b[(p,q)],(F(D),F(0)))))
        C[(p,q)]=c
assert C[(0,0)]==WZERO
S=WZERO
for v in C.values():
    abs2=wsqabs(v)
    assert abs2[0][1]==0 and abs2[1][1]==0
    S=wadd(S,abs2)

expected=( (F(64)*R2_pair[0],F(0)),(F(64)*R2_pair[1],F(0)) )
assert S==expected
assert all(C[g]!=WZERO for g in C if g!=(0,0))

# Cross-check the independent d4 fourth-moment value against immutable formula.
assert T4==F(
    8353167211209230728517590005471547847848698107426970900810691223226324994820916,
    3977698672567759607530255786954761616853567606016522166771450776458531640625
)

# Exact generic test for the eigenvalue root calculation, all d>=2:
# d*x^2 - 2*x - (d-2) = d*(x-1)*(x+(d-2)/d).
for d in range(2,100):
    low=-F(d-2,d)
    high=F(1)
    assert d*low**2-2*low-(d-2)==0
    assert d*high**2-2*high-(d-2)==0

# Machine certificate stores the exact whole convolution coefficient list.
def fmt(q: F): return str(q.numerator) if q.denominator==1 else f'{q.numerator}/{q.denominator}'
def fmt_w(v):
    return {
        'rational_real':fmt(v[0][0]), 'rational_imag':fmt(v[0][1]),
        'sqrt5_real':fmt(v[1][0]), 'sqrt5_imag':fmt(v[1][1]),
    }
cert={
  'version':'R12','date_kst':'2026-11-18','status':'PASS',
  'method':'Exact Fraction-based arithmetic in Q(i,sqrt5), no float comparisons',
  'dimension':D,
  'trace_A_squared':'60',
  'trace_A_cubed':fmt(T),
  'trace_A_fourth':fmt(T4),
  'delta_exact_basis_1_sqrt5':[fmt(x) for x in Delta_pair],
  'residual_norm_squared_basis_1_sqrt5':[fmt(x) for x in R2_pair],
  'residual_norm_squared_rational_lower':fmt(R2_lo),
  'residual_norm_squared_rational_upper':fmt(R2_hi),
  'proved_strict_bound':'0 < norm_F(B^2-B)^2 < 93/10^12',
  'twisted_convolution_sum_squared_basis_1_sqrt5':[fmt(x[0]) for x in S],
  'convolution_coefficients':{f'{p},{q}':fmt_w(z) for (p,q),z in sorted(C.items())},
  'zero_coefficient_exact':'C_0,0 = 0',
  'nonzero_coefficients_count':sum(z!=WZERO for z in C.values()),
  'parseval_identity_exact':'sum_g |C_g|^2 = 64 norm_F(B^2-B)^2',
  'two_sided_inequality_exact':'delta^2 < norm_F(B^2-B)^2 < (3/2)delta',
  'all_dimensions_theorem':'Main.tex: R12 spectral and Parseval proof; finite program only tests d4',
  'universal_SIC_existence':'NOT CLOSED'
}
out=ROOT/'certificates/r12_exact.json'
out.write_text(json.dumps(cert,indent=2,ensure_ascii=False)+'\n')
print('PASS R12 d4 exact fourth moment, 16 full WH convolution coefficients, Parseval, bounds.')
print('T4 =',fmt(T4))
print('Delta certified <',float(Delta_hi),' (display diagnostic)')
print('Norm(B^2-B)^2 certified <',float(R2_hi),' (display diagnostic)')
print('Nonzero convolution coefficients:',cert['nonzero_coefficients_count'])
