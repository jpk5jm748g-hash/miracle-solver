"""Exact Fraction interval arithmetic for the dimensionless Lorentz TEM slab.
No floating-point arithmetic enters the interval endpoints or inclusion tests.
"""
from fractions import Fraction as Q
from math import factorial
import json
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING

class I:
    def __init__(self,a,b=None):
        self.a,self.b=Q(a),Q(a if b is None else b)
        assert self.a<=self.b
    def __add__(self,y):
        y=iv(y);return I(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,y):return self+-iv(y)
    def __rsub__(self,y):return iv(y)+-self
    def __mul__(self,y):
        y=iv(y);v=[a*b for a in (self.a,self.b) for b in (y.a,y.b)];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=iv(y);assert not y.a<=0<=y.b
        return self*I(1/y.b,1/y.a)
    def sq(self):return I(0 if self.a<=0<=self.b else min(self.a**2,self.b**2),max(self.a**2,self.b**2))
    def strings(self):
        with localcontext() as ctx:
            ctx.prec=45;ctx.rounding=ROUND_FLOOR;lo=Decimal(self.a.numerator)/Decimal(self.a.denominator)
            ctx.rounding=ROUND_CEILING;hi=Decimal(self.b.numerator)/Decimal(self.b.denominator)
        return [str(lo),str(hi)]

def iv(x):return x if isinstance(x,I) else I(x)
class C:
    def __init__(self,r=0,i=0):self.r,self.i=iv(r),iv(i)
    def __add__(self,y):
        y=cv(y);return C(self.r+y.r,self.i+y.i)
    __radd__=__add__
    def __neg__(self):return C(-self.r,-self.i)
    def __sub__(self,y):return self+-cv(y)
    def __rsub__(self,y):return cv(y)+-self
    def __mul__(self,y):
        y=cv(y);return C(self.r*y.r-self.i*y.i,self.r*y.i+self.i*y.r)
    __rmul__=__mul__
    def abs2(self):return self.r.sq()+self.i.sq()
    def __truediv__(self,y):
        y=cv(y);t=self*C(y.r,-y.i);d=y.abs2();return C(t.r/d,t.i/d)

def cv(x):return x if isinstance(x,C) else C(x)

def evaluate(nu,M=22):
    # k=L=omega0=c=1; omega_r=8/5, omega_p=4/5.
    A=Q(39,25);p=Q(16,25)
    er=1+p*A/(A*A+nu*nu);ei=p*nu/(A*A+nu*nu)
    z=C(er,ei);B=er+ei
    def series(j):
        # sum n=0..M, bound omitted Taylor series by first omitted majorant/geometric ratio.
        val=C();power=C(1)
        for n in range(M+1):
            val+=power*Q(1,factorial(2*n+j));power=power*(-z)
        ratio=B/Q((2*M+4+j)*(2*M+3+j));assert ratio<1
        tail=B**(M+1)/factorial(2*M+2+j)/(1-ratio)
        return val+C(I(-tail,tail),I(-tail,tail))
    c,s,h=[series(j) for j in range(3)]
    i=C(0,1);D=c-i*s;a=(s-i*h)/D
    out=h/D;total=(-(1-s)/z+a*h).i
    port=out.abs2();absorp=total-port;beta=port/total
    assert total.a>0 and absorp.a>0 and 0<beta.a<=beta.b<1
    assert beta.b-beta.a<Q(1,10**42)
    return dict(nu=str(nu),eps_real=str(er),eps_imag=str(ei),beta=beta.strings(),total=total.strings(),port=port.strings(),absorption=absorp.strings(),width_upper=I(beta.b-beta.a).strings()[1],terms=M+1)

if __name__=='__main__':
    data=[evaluate(Q(1,5000)),evaluate(Q(1,500)),evaluate(Q(1,50)),evaluate(Q(1,5))]
    print(json.dumps(data,indent=2))
    # The material certificate implies a strict rational full-cycle bound.
    case=data[2]
    I_lo=Q(case['total'][0]);er=Q(case['eps_real']);ei=Q(case['eps_imag'])
    du=ei/((Q(64)-er)**2*I_lo)
    assert du<Q('0.000005111') and Q(case['beta'][0])>Q('0.997116')
    assert sum(Q(16**n,factorial(n)) for n in range(17))>10**6
    assert Q(22,7)/(1000-Q(1,4))<Q('0.003144')
    lb=(Q('0.997116')*(1-Q(1,10**6)))**2*(1-Q('0.003144')-Q('0.0005111'))
    assert lb>Q('0.9906')
    from pathlib import Path
    (Path(__file__).resolve().parent/'r03_cycle_certificate.json').write_text(json.dumps(dict(dark_upper=str(Q('0.000005111')),beta_lower=str(Q('0.997116')),cycle_lower_exact=str(lb),cycle_lower_decimal=I(lb).strings(),certified_strict_target='0.9906'),indent=2)+'\n')
