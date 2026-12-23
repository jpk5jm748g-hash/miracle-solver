#!/usr/bin/env python3
"""Exact rational enclosures of the even ring's alternating decay eigenvalue.
No floating-point arithmetic is used in the certification. The interval comes
from Machin's formula, alternating Bessel series and a geometric alias tail.
"""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
import csv, pathlib
P=pathlib.Path(__file__).resolve().parent

def atan_interval(q,K=80):
    # even K: upper S_K, lower S_{K+1}
    s=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(K+1)),F(0))
    return s-F(1,(2*K+3)*q**(2*K+3)),s
al,au=atan_interval(5);bl,bu=atan_interval(239)
xl,xu=F(2,5)*(16*al-4*bu),F(2,5)*(16*au-4*bl)
# Round the proven pi interval outwards to 45 decimal places for speed.
scale=10**45
xl=F(xl.numerator*scale//xl.denominator,scale)
xu=F(-(-xu.numerator*scale//xu.denominator),scale)
assert 0<xl<xu<2

@lru_cache(None)
def I(j):
    # int_0^pi sin^(2j+3)(theta) dtheta (rational)
    return F(2)*F(2**(2*j+2)*factorial(j+1)**2,factorial(2*j+3))

def polynomial_integral(l,K,lower):
    # Integral of sin^3(theta) S_K(x sin(theta))^2 dtheta.
    coef=[F((-1)**j,2**(l+2*j)*factorial(j)*factorial(l+j)) for j in range(K+1)]
    p=[F(0)]*(2*K+1)
    for i,a in enumerate(coef):
        for j,b in enumerate(coef): p[i+j]+=a*b
    out=F(0)
    for j,c in enumerate(p):
        x=xl if (c>=0)==lower else xu
        out+=c*x**(2*l+2*j)*I(l+j)
    return out

def enclosure(N):
    m=N//2
    # positive and negative aliases ±m, ±3m, ±5m, ±7m
    L=F(3*N,2)*sum((polynomial_integral(l,13,True) for l in range(m,8*m,2*m)),F(0))
    U=F(3*N,2)*sum((polynomial_integral(l,12,False) for l in range(m,8*m,2*m)),F(0))
    l=9*m
    a2=(xu/2)**(2*l)/factorial(l)**2
    r=(xu/(2*(l+1)))**(4*m)
    U+=2*N*a2/(1-r)
    assert 0<L<U
    return L,U

def outward(x,digits=65,up=False):
    v=x*10**digits
    n=-(-v.numerator//v.denominator) if up else v.numerator//v.denominator
    s=str(n).zfill(digits+1)
    return s[:-digits]+'.'+s[-digits:]

with (P/'ring_rational_intervals.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['N','lower_inclusive','upper_inclusive','relative_width_upper'])
    for N in (4,8,12,16,24,32):
        l,u=enclosure(N)
        lo,hi=outward(l),outward(u,up=True)
        rel=outward((u-l)/l,digits=45,up=True)
        w.writerow([N,lo,hi,rel]);print(N,lo,hi,rel)
