#!/usr/bin/env python3
"""R11: exact rational Cayley d=4 certificate, integer-square-root intervals.
No floating-point arithmetic is used in any PASS assertion.
"""
from __future__ import annotations
import json
from pathlib import Path
from fractions import Fraction as F
from math import isqrt

ROOT=Path(__file__).resolve().parents[1]
D=4
REPS=[(0,1),(1,0),(1,1),(1,2),(1,3),(2,1)]
SELF=[(0,2),(2,0),(2,2)]
T_CAYLEY=[F(-665,153),F(-665,153),F(1493,251),F(409,256),F(39,232),F(87,139)]
# exact Q(i) arithmetic with Fraction pairs for independent implementation.
ZERO=(F(0),F(0)); ONE=(F(1),F(0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def conj(a):return (a[0],-a[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def pow_i(k):return [ONE,(F(0),F(1)),(F(-1),F(0)),(F(0),F(-1))][k%4]
def cayley(t):return ((1-t*t)/(1+t*t), 2*t/(1+t*t))
def matzero():return [[ZERO for _ in range(D)] for _ in range(D)]
def matmul(A,B):
 C=matzero()
 for i in range(D):
  for j in range(D):
   s=ZERO
   for k in range(D):s=add(s,mul(A[i][k],B[k][j]))
   C[i][j]=s
 return C
def trace(A):
 s=ZERO
 for j in range(D):s=add(s,A[j][j])
 return s

def U(p,q):
 A=matzero()
 for j in range(D):A[(j+p)%D][j]=pow_i(q*j)
 return A
coeff={}
for g,t in zip(REPS,T_CAYLEY):
 z=cayley(t)
 assert mul(z,conj(z))==ONE
 coeff[g]=z
 p,q=g
 coeff[(-p)%D,(-q)%D]=mul(pow_i(p*q),conj(z))
for g in SELF:coeff[g]=ONE
assert len(coeff)==D*D-1
A=matzero()
for (p,q),z in coeff.items():
 M=U(p,q)
 for i in range(D):
  for j in range(D): A[i][j]=add(A[i][j],mul(z,M[i][j]))
assert all(A[i][j]==conj(A[j][i]) for i in range(D) for j in range(D))
assert trace(A)==ZERO
T2=trace(matmul(A,A))
assert T2==(F(60),F(0))
T3=trace(matmul(matmul(A,A),A))
assert T3[1]==0
T=T3[0]
M=30
sqrt5_floor=isqrt(5*10**(2*M))
l=F(sqrt5_floor,10**M); u=F(sqrt5_floor+1,10**M)
assert l*l<5<u*u
# Exact upper/lower bounds of cubic deficit Delta_4 =3/8 - T/(320 sqrt(5)).
low=F(3,8)-T/(320*l)
up=F(3,8)-T/(320*u)
assert low>0
assert up<F(7,50_000_000_000) # 1.4e-10
# R10 exact single-coordinate optimum is below this rational 6-coordinate witness:
# R10 maximum 144+24 phi^(5/2); bound using rationals for sqrt5, then interval for sqrt(phi).
# use 30-digit integer sqrt bounding of phi interval and integer inequalities.
phi_lo=(1+l)/2; phi_hi=(1+u)/2
# strictly upper-bound 24 phi^2 sqrt(phi): use sqrt(phi_hi) <= up via integer sqrt of numerator
# explicit coarse rational bound sqrt(phi_hi) < 12721/10000 = 1.2721? true sqrt(phi)=1.27201965.
assert phi_hi < F(12721,10000)**2
r10_upper=F(144)+24*(phi_hi**2)*F(12721,10000)
# coarse bound weaker than T, use more accurate integer sqrt via isqrt of rational cross multiply
NUM=10**30
from math import isqrt
# s^2 <= phi_hi; s integer from integer quotient
s=isqrt((phi_hi.numerator*NUM*NUM)//phi_hi.denominator)
assert F(s,NUM)**2 <= phi_hi < F(s+1,NUM)**2
r10_upper=F(144)+24*phi_hi**2 * F(s+1,NUM)
assert T > r10_upper
# Frobenius rounding bound with d=4: ||B-R||_F^2 <= 2 Delta, V_4 <= 8(1+1/sqrt5)^2 Delta.
# upper bound use sqrt5>2: 8*(1+1/2)^2 Delta=18 Delta <18/5e9.
assert 18*up < F(126,50_000_000_000)

def pretty_fraction(q):return str(q.numerator) if q.denominator==1 else f'{q.numerator}/{q.denominator}'
cert={
  'version':'R11','status':'PASS','dimension':4,'method':'exact rational arithmetic over Q(i)',
  'representatives':[list(g) for g in REPS],
  'tangent_half_angle_rationals':[pretty_fraction(x) for x in T_CAYLEY],
  'self_inverse_coefficients':['1','1','1'],
  'trace_A': '0', 'trace_A_squared':'60','trace_A_cubed_exact':pretty_fraction(T),
  'sqrt5_interval_lower':pretty_fraction(l), 'sqrt5_interval_upper':pretty_fraction(u),
  'delta_lower_rational':pretty_fraction(low), 'delta_upper_rational':pretty_fraction(up),
  'proved_strict_inequalities':['0 < Delta_4', 'Delta_4 < 7/50000000000', 'Trace(A^3) > R10 exact coordinate optimum'],
  'universal_wh_SIC_existence':'NOT CLOSED',
  'proof_note':'General uniform rational Cayley net theorem is proved in Main.tex; finite code checks d=4 only.'
}
out=ROOT/'certificates/r11_exact.json';out.write_text(json.dumps(cert,indent=2,ensure_ascii=False)+'\n')
print('PASS d4 Q(i) certificate. Trace A^3 rational:',pretty_fraction(T))
print('Decimal diagnostics only:',float(T),'Delta interval',float(low),float(up),'R10 maximum upper',float(r10_upper))
