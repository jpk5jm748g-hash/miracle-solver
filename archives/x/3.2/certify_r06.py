"""Outward-rounded interval certificate for the R06 normalized benchmark.
All input constants are decimal strings or exact integers.  Binary subdivision
endpoints are Fractions. No optimization-library tolerance certifies a bound.
mpmath.iv backend is used, not a formal proof assistant.
"""
from fractions import Fraction as Q
import json, time
from pathlib import Path
import mpmath
from mpmath import iv
iv.dps=35
I=iv.mpf

def rat(x): return I(x.numerator)/I(x.denominator) if isinstance(x,Q) else I(x)
def interval(a,b):
    return I([rat(a).a,rat(b).b])
ph=1/(1+iv.exp(I('0.5')));pc=1/(1+iv.exp(I(2)));D=ph-pc;B=ph+pc-2*ph*pc
E=I('0.02')*iv.log(I(98)); L=E*I('0.97'); T0=I('0.2')+4*iv.pi/30+iv.pi/10+E; AUX=I('0.005')

def valgrad(x,y):
    s=iv.sin(x)**2; a=iv.exp(-y); r=1-a; den=r+2*a*s
    d=D*r/den; b=B-D*(D-d)/(1+a)
    n=s*(d-L*b)-AUX; t=x+y+T0
    ds=-2*a*d/den; da=-2*s*D/den**2
    ns=d-L*b+s*(1-L*D/(1+a))*ds
    na=s*((1-L*D/(1+a))*da-L*D*(D-d)/(1+a)**2)
    return n/t, (ns*iv.sin(2*x)*t-n)/t**2, (-a*na*t-n)/t**2

class Jet:
    def __init__(self,v,g=None,h=None):
        self.v=I(v); self.g=[I(0),I(0)] if g is None else g;self.h=[[I(0),I(0)],[I(0),I(0)]] if h is None else h
    @staticmethod
    def cv(z):return z if isinstance(z,Jet) else Jet(z)
    def __add__(self,o):
        o=Jet.cv(o);return Jet(self.v+o.v,[self.g[i]+o.g[i] for i in range(2)],[[self.h[i][j]+o.h[i][j] for j in range(2)]for i in range(2)])
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,o):return self+(-Jet.cv(o))
    def __rsub__(self,o):return Jet.cv(o)+(-self)
    def __mul__(self,o):
        o=Jet.cv(o);return Jet(self.v*o.v,[self.g[i]*o.v+self.v*o.g[i] for i in range(2)],[[self.h[i][j]*o.v+self.g[i]*o.g[j]+self.g[j]*o.g[i]+self.v*o.h[i][j] for j in range(2)]for i in range(2)])
    __rmul__=__mul__
    def fn(self,v,d,dd):return Jet(v,[d*z for z in self.g],[[d*self.h[i][j]+dd*self.g[i]*self.g[j] for j in range(2)]for i in range(2)])
    def inv(self):return self.fn(1/self.v,-1/self.v**2,2/self.v**3)
    def __truediv__(self,o):return self*Jet.cv(o).inv()
    def __rtruediv__(self,o):return Jet.cv(o)*self.inv()
    def sin(self):return self.fn(iv.sin(self.v),iv.cos(self.v),-iv.sin(self.v))
    def exp(self):
        v=iv.exp(self.v);return self.fn(v,v,v)

def hessian(x,y):
    x=Jet(x,[I(1),I(0)]);y=Jet(y,[I(0),I(1)]);u=x.sin();s=u*u;a=(-y).exp();r=1-a
    d=r*D/(r+2*a*s);b=Jet(B)-Jet(D)*(Jet(D)-d)/(1+a)
    n=s*(d-b*L)-AUX;t=x+y+T0;return (n/t).h

def main():
    target=(Q('1.45160'),Q('1.45163'),Q('2.47210'),Q('2.47215'))
    candidate=(Q('1.45161456'),Q('2.47212563'));p0=I('0.0355009701');p1=I('0.0355009710')
    v0,_,_=valgrad(*map(rat,candidate));assert v0.a>p0
    assert (D*I('0.1')**2/T0).b<p0
    assert (D*(iv.exp(I('0.1'))-1)/(2*T0)).b<p0
    assert (D/8).b<p0
    # Positive maximizer cannot have x=pi/2: dP/dx=-n/T^2<0.
    # Any global maximizer is interior to this search rectangle.
    stack=[(Q('0.1'),Q('1.6'),Q('0.1'),Q(8))];count=0;cut_value=0;cut_gradient=0;kept=0
    while stack:
        a,b,c,d=box=stack.pop();count+=1
        assert count<500000,'subdivision limit'
        if a>=target[0] and b<=target[1] and c>=target[2] and d<=target[3]:kept+=1;continue
        X,Y=interval(a,b),interval(c,d);V,Vx,Vy=valgrad(X,Y)
        if V.b<p0:cut_value+=1;continue
        if Vx.a>0 or Vx.b<0 or Vy.a>0 or Vy.b<0:cut_gradient+=1;continue
        # mean-value bound to improve interval pruning
        xc,yc=(a+b)/2,(c+d)/2;v,_,_=valgrad(rat(xc),rat(yc))
        ub=v+Vx*interval(a-xc,b-xc)+Vy*interval(c-yc,d-yc)
        if ub.b<p0:cut_value+=1;continue
        if b-a >= (d-c)/2:
            stack.append((a,xc,c,d));stack.append((xc,b,c,d))
        else:
            stack.append((a,b,c,yc));stack.append((a,b,yc,d))
    assert kept>0
    X,Y=interval(*target[:2]),interval(*target[2:]);v,gx,gy=valgrad(X,Y)
    x0,y0=candidate
    upper=v0+gx*interval(target[0]-x0,target[1]-x0)+gy*interval(target[2]-y0,target[3]-y0)
    assert upper.b<p1,(upper,p1)
    H=hessian(X,Y); det=H[0][0]*H[1][1]-H[0][1]*H[1][0]
    assert H[0][0].b<0 and det.a>0,(H,det)
    data=dict(backend='mpmath.iv',mpmath_version=mpmath.__version__,decimal_precision=iv.dps,boxes=count,value_exclusions=cut_value,gradient_exclusions=cut_gradient,retained_boxes=kept,unique_optimizer_rectangle=[str(float(z)) for z in target],objective_certified_decimal_bounds=['0.0355009701','0.0355009710'],candidate_interval=str(v0),upper_interval=str(upper),hessian=[[str(z) for z in row]for row in H],determinant_interval=str(det),status='PASS')
    Path(__file__).with_name('certificate_r06.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
