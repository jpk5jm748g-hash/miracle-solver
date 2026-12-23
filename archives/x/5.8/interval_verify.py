"""Exact rational interval evaluation of the H2+ Ritz integrals.
No external solver. Alternating Taylor series bounds exp(-x) for rational x.
Output rational intervals converted OUTWARD to 12 decimal places for display.
"""
from fractions import Fraction as Q
import json, pathlib
class I:
    def __init__(self,a,b=None):
        self.a=Q(a);self.b=Q(a if b is None else b); assert self.a<=self.b
    @staticmethod
    def conv(x): return x if isinstance(x,I) else I(x)
    def __add__(self,x):
        x=I.conv(x); return I(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self): return I(-self.b,-self.a)
    def __sub__(self,x): return self+-I.conv(x)
    def __rsub__(self,x): return I.conv(x)+-self
    def __mul__(self,x):
        x=I.conv(x); q=[self.a*x.a,self.a*x.b,self.b*x.a,self.b*x.b];return I(min(q),max(q))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I.conv(x);assert not x.a<=0<=x.b;return self*I(1/x.b,1/x.a)
    def __rtruediv__(self,x): return I.conv(x)/self
    def print_bounds(self,d=12):
        scale=10**d; lo=(self.a*scale).__floor__(); hi=(self.b*scale).__ceil__()
        def fmt(n):
            sign='-' if n<0 else ''; n=abs(n);return f'{sign}{n//scale}.{n%scale:0{d}d}'
        return [fmt(lo),fmt(hi)]

def exp_minus(x):
    x=Q(x); assert 0<=x<=12
    # After term 100 the absolute terms decrease, so the even and odd partial sums bracket the exact value.
    term=Q(1); total=term
    for n in range(1,101): term*= -x/n;total+=term
    next_term=term*(-x/101)
    return I(total+next_term,total)

def verify():
    rows=[]
    for R in map(Q,['0.75','1','1.5','2','2.5','3','4','6']):
        S=exp_minus(R)*(1+R+R*R/3); J=-1/R+exp_minus(2*R)*(1+1/R); K=-exp_minus(R)*(1+R)
        assert S.a>0 and S.b<1
        A=J-Q(1,2); B=K-S/2
        g=(A+B)/(1+S)+1/R; u=(A-B)/(1-S)+1/R; diff=u-g
        assert g.a>=-2+1/R and diff.a>0 and u.b<1/R
        assert max(g.b-g.a,u.b-u.a,diff.b-diff.a)<Q(1,10**40)
        rows.append(dict(R=str(R),even_Ha=g.print_bounds(),odd_Ha=u.print_bounds(),split_Ha=diff.print_bounds(),odd_below_essential_threshold=True,rigorous_internal_width_lt='1e-40 Ha'))
    return rows
if __name__=='__main__':
    rows=verify(); out=pathlib.Path(__file__).resolve().parent/'interval_results.json';out.write_text(json.dumps(rows,indent=2)+'\n');print('PASS: 8 rational-interval rows; odd trial below essential spectrum; projected splitting > 0.')
