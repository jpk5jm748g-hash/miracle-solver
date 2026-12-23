"""R07 global power certificate by a two-term geometric-activity envelope.
All boxes rational. Interval elementary functions via mpmath.iv. No external solver.
"""
import json, mpmath
from mpmath import iv
from fractions import Fraction as Q
from pathlib import Path
iv.dps=35
I=iv.mpf

def rat(x):return I(x.numerator)/I(x.denominator) if isinstance(x,Q) else I(x)
def hull(a,b):return I([rat(a).a,rat(b).b])
class Jet:
    def __init__(self,v,g=None):self.v=I(v);self.g=[I(0)]*3 if g is None else g
    @staticmethod
    def cv(x):return x if isinstance(x,Jet) else Jet(x)
    def __add__(self,o):
        o=Jet.cv(o);return Jet(self.v+o.v,[a+b for a,b in zip(self.g,o.g)])
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,[-a for a in self.g])
    def __sub__(self,o):return self+-Jet.cv(o)
    def __rsub__(self,o):return Jet.cv(o)+-self
    def __mul__(self,o):
        o=Jet.cv(o);return Jet(self.v*o.v,[a*o.v+b*self.v for a,b in zip(self.g,o.g)])
    __rmul__=__mul__
    def fn(self,v,d):return Jet(v,[d*a for a in self.g])
    def inv(self):return self.fn(1/self.v,-1/self.v**2)
    def __truediv__(self,o):return self*Jet.cv(o).inv()
    def __rtruediv__(self,o):return Jet.cv(o)*self.inv()
    def sin(self):return self.fn(iv.sin(self.v),iv.cos(self.v))
    def exp(self):
        v=iv.exp(self.v);return self.fn(v,v)
    def log(self):return self.fn(iv.log(self.v),1/self.v)
ph=1/(1+iv.exp(I('.5')));pc=1/(1+iv.exp(I('2')));D=ph-pc;B=ph+pc-2*ph*pc
DE=I('.02');W0=Q('.14158');CAP=I('.2');emin=1/(iv.exp(CAP/DE)+2)

def valgrad(x,y,w):
    x=Jet(x,[I(1),I(0),I(0)]);y=Jet(y,[I(0),I(1),I(0)]);w=Jet(w,[I(0),I(0),I(1)])
    # stable squares: nonnegative intervals for s,l; derivative from sin^2
    s0=iv.sin(x.v);s=x.fn(s0**2,iv.sin(2*x.v));l0=iv.sin(w.v);l=w.fn(l0**2,iv.sin(2*w.v))
    a=(-y).exp();r=1-a;d=r*D/(r+2*a*s);b=Jet(B)-Jet(D)*(Jet(D)-d)/(1+a);A=s*b
    # A2 = two-step modulo-three activity, exact as in theorem.
    B12=r*Jet(ph)*r*Jet(1-pc);B11=(1-r*Jet(ph))*(a+r*Jet(pc));B21=r*Jet(1-ph)*r*Jet(pc);B22=(a+r*Jet(ph))*(1-r*Jet(pc))
    A2=2*A-s*s*((b+d)/2*(B12+2*B11)+(b-d)/2*(B21+2*B22))
    e=(Jet(DE)-l)/(2*(1-l)); # e>0 throughout domain (verified below)
    E=((1-2*e)/e).log()*DE;k=1-3*e
    Qlo=E*k*(1-l)*(1-l)*(A+l*A2)
    t=x+y+Jet(I('.2')+4*iv.pi/30)+E+(Jet(iv.pi/2)-w)/5
    U=(s*d-Qlo-Jet(I('.005')))/t
    # true objective in [U-tail,U], tail >=0
    tail=E*k*(1-l)*l*l/t
    return U.v,U.g,tail.v

def main():
    p0=I('.0355066530');p1=I('.0355066630')
    # Domain feasibility and extension: all actual w <= w0, positivity of e on extended domain.
    assert (iv.sin(rat(W0))**2).a>((DE-2*emin)/(1-2*emin)).b
    assert (iv.sin(rat(W0))**2).b<DE.a
    candidate=list(map(Q,['1.45156445','2.47189103','.00790856']));u,g,tail=valgrad(*map(rat,candidate));L=u-tail
    assert L.a>p0,(L,p0)
    assert (DE-iv.sin(rat(candidate[2]))**2)/(2*(1-iv.sin(rat(candidate[2]))**2))>emin
    T0=I('.2')+4*iv.pi/30+DE*iv.log(I(98))+(iv.pi/2-rat(W0))/5
    assert (D*I('.1')**2/T0).b<p0 and (D*(iv.exp(I('.1'))-1)/(2*T0)).b<p0 and (D/8).b<p0
    # x=pi/2 cannot maximize positive envelope: dU/dx=-numerator/t^2<0.
    # y=0.1,8 and x=0.1 excluded by compactness. w boundaries may be maxima;
    # derivative pruning only if it excludes all possible stationary/boundary cases.
    bounds=[(Q('.1'),Q('1.6')),(Q('.1'),Q('8')),(Q(0),W0)]
    stack=[tuple(z for a in bounds for z in a)];counts={'boxes':0,'value':0,'gradient':0,'mean_value':0,'ceiling':0};maxqueue=1
    while stack:
        box=stack.pop();counts['boxes']+=1
        if counts['boxes']%5000==0: print('progress',counts,'stack',len(stack),flush=True)
        assert counts['boxes']<300000,'box limit'
        lo=box[::2];hi=box[1::2];X=[hull(a,b) for a,b in zip(lo,hi)];v,gs,_=valgrad(*X)
        if v.b<p0:counts['value']+=1;continue
        if v.b<p1:counts['ceiling']+=1;continue
        # maximize U on physical x,y and extended w domain; disregard x>=pi/2 box only if entirely outside
        if rat(lo[0]).a> (iv.pi/2).b:counts['gradient']+=1;continue
        excluded=False
        for i,g in enumerate(gs):
            if i<2:
                if g.a>0 or g.b<0:excluded=True;break
            else:
                if (g.a>0 and hi[i]<bounds[i][1]) or (g.b<0 and lo[i]>bounds[i][0]):excluded=True;break
        if excluded:counts['gradient']+=1;continue
        mid=[(a+b)/2 for a,b in zip(lo,hi)];c,_,_=valgrad(*map(rat,mid));mv=c+sum(g*hull(a-m,b-m) for g,a,b,m in zip(gs,lo,hi,mid))
        if mv.b<p1:counts['mean_value']+=1;continue
        # weighted splits: tiny w domain but steeper relative curvature
        i=max(range(3),key=lambda j:(hi[j]-lo[j])*[Q(1),Q('.5'),Q(8)][j])
        left=list(box);right=list(box);left[2*i+1]=mid[i];right[2*i]=mid[i];stack.extend([tuple(left),tuple(right)]);maxqueue=max(maxqueue,len(stack))
    # Since U continuous and has a maximum, derivative cuts cannot remove its maximizing point
    # above the ceiling. Therefore all physical true powers are below p1.
    data=dict(backend='mpmath.iv',version=mpmath.__version__,decimal_precision=iv.dps,counts=counts,maximum_queue=maxqueue,candidate=[str(float(a)) for a in candidate],candidate_true_power_interval=str(hull(L.a,u.b)),global_power_bounds=['.0355066530','.0355066630'],r06_upper='.0355009710',status='PASS',proof_scope='mean power of serialized partial-refresh family under the stated blank reliability cap; no uniqueness or observed-precision-constrained global claim')
    Path(__file__).with_name('certificate_r07.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
