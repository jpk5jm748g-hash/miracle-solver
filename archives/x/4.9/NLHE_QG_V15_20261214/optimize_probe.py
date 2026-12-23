"""Exact rational bracketing for the unique optimal opposite-probe radius.
For R2=2 R1, maximize [log x-log(2)*(x*x-1)/3]/x, 1<x<2.
All sign tests below are performed in Python fractions.
"""
from fractions import Fraction as Q

def log_bounds(x, terms=14):
    x=Q(x)
    assert x>=1
    z=(x-1)/(x+1)
    approx=sum((2*z**(2*j+1)/Q(2*j+1)) for j in range(terms))
    rem=2*z**(2*terms+1)/(Q(2*terms+1)*(1-z*z))
    return approx,approx+rem

def g_bounds(x):
    lo2,hi2=log_bounds(2)
    lox,hix=log_bounds(x)
    c=(1+x*x)/3
    return 1-hix-c*hi2,1-lox-c*lo2

for x in (Q(138,100),Q(139,100)):
    lo,hi=g_bounds(x)
    print('x=',x,'G exact rational interval=',lo,hi)
    print('numeric display',float(lo),float(hi))
assert g_bounds(Q(138,100))[0]>0
assert g_bounds(Q(139,100))[1]<0
print('CERTIFIED: 1.38 < r_star/R1 < 1.39, unique since G_prime<0 on (1,2)')
