#!/usr/bin/env python3
"""Directed rational interval enclosure of the exact matched-sine time optimum.
Only Fraction arithmetic. Each operation is outward-rounded on a 10^-50 grid.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
import json
Q=10**50

def lo(q):
    q=F(q); return F((q.numerator*Q)//q.denominator,Q)
def hi(q): return -lo(-F(q))
class I:
    def __init__(self,a,b=None):
        self.a=lo(a); self.b=hi(a if b is None else b); assert self.a<=self.b
    def __add__(s,o):
        o=conv(o);return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s):return I(-s.b,-s.a)
    def __sub__(s,o):return s+-conv(o)
    def __rsub__(s,o):return conv(o)+-s
    def __mul__(s,o):
        o=conv(o);v=[a*b for a in (s.a,s.b) for b in (o.a,o.b)];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(s,o):
        o=conv(o);assert not o.a<=0<=o.b
        return s*I(1/o.b,1/o.a)
    def __rtruediv__(s,o):return conv(o)/s
    def __pow__(s,n):
        assert isinstance(n,int) and n>=0
        result=I(1)
        for _ in range(n):result=result*s
        return result

def conv(o):return o if isinstance(o,I) else I(o)

def atan_scalar(x,n=40):
    assert 0<=x<1
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
    t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(s,t),max(s,t)
def atan(x):
    x=conv(x); return I(atan_scalar(x.a)[0],atan_scalar(x.b)[1])
def exp_scalar(x,n=24):
    assert 0<=x<1
    term=s=F(1)
    for k in range(1,n+1):
        term*=x/k;s+=term
    tail=term*x/(n+1)/(1-x/(n+2))
    return s,s+tail
def exp(x):
    x=conv(x);return I(exp_scalar(x.a)[0],exp_scalar(x.b)[1])
PI=16*atan(F(1,5))-4*atan(F(1,239)) # Machin identity
assert PI.a>F(314159,100000) and PI.b<F(314160,100000)
r=F(1,10**6)
def eval_D(x):
    x=conv(x); z=r*x; b=2*PI; a=b/(x+z); u=atan(a)/PI; L=1-u
    co=(1-a*a)/(1+a*a); si=-2*a/(1+a*a); w=2*a*a/(1+a*a)
    ez=exp(z*L); den=z*z+b*b; N=ez*(z*co+b*si)-z
    C=N/den; J=(ez-1)/z-C
    J1=(ez*(z*L-1)+1)/(z*z)-(ez*(L*(z*co+b*si)+co)-1)/den+2*z*C/den
    D=J+ez*w/x
    deriv=r*J1+ez*w*(r*L/x-1/(x*x))
    return D,deriv,u

xl=F('112.01204898701845');xh=F('112.01204898701846')
_,dl,_=eval_D(xl);_,dh,_=eval_D(xh)
assert dl.b<0<dh.a,(dl.a,dl.b,dh.a,dh.b)
D,_,u=eval_D(I(xl,xh));p=1/D;err=1-p**6

def fmt(a,up):
    with localcontext() as c:
        c.prec=90;c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return str((Decimal(a.numerator)/Decimal(a.denominator)).quantize(Decimal('1e-38'),rounding=c.rounding))
def pair(x):return [fmt(x.a,False),fmt(x.b,True)]
result={'scope':'Exact rational outward interval; strict convexity proof in manuscript. Unique matched-sine time optimum for lambda/K=1e-6 only.', 'pi':pair(PI),'optimal_KT':pair(I(xl,xh)),'derivative_at_lower':pair(dl),'derivative_at_upper':pair(dh),'D_at_optimum':pair(D),'matched_probability_optimum':pair(p),'six_window_error_at_optimum':pair(err),'maximizing_time_fraction':pair(u)}
print(json.dumps(result,indent=2))
