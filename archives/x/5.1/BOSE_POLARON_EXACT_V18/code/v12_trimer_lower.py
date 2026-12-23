"""Deterministic fixed-point interval certificate for the correlated positive trimer trial.
All interval endpoints are integers divided by 10**12. Exact integer operations,
no floating point in acceptance. The domain subdivision covers all distance triples.
"""
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json,time
Q=10**12
class I:
 __slots__=('l','h')
 def __init__(self,l,h=None): self.l=l;self.h=l if h is None else h;assert self.l<=self.h
 def __add__(a,b):return I(a.l+b.l,a.h+b.h)
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-b
 def __mul__(a,b):
  p=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h);return I(min(p)//Q,-((-max(p))//Q))
 def __truediv__(a,b):
  assert b.l>0
  p=[(a.l*Q)//b.l,(a.l*Q)//b.h,(a.h*Q)//b.l,(a.h*Q)//b.h]
  h=[-((-a.l*Q)//b.l),-((-a.l*Q)//b.h),-((-a.h*Q)//b.l),-((-a.h*Q)//b.h)]
  return I(min(p),max(h))
 def sq(a):
  if a.l>=0:return I(a.l*a.l//Q,-((-a.h*a.h)//Q))
  if a.h<=0:return (-a).sq()
  return I(0,-((-max(a.l*a.l,a.h*a.h))//Q))
 def __repr__(self):return f'[{self.l/Q},{self.h/Q}]'
def C(v):
 x=F(str(v))*Q;return I(x.numerator//x.denominator,-((-x.numerator)//x.denominator))
Z=C(0);one=C(1);two=C(2);three=C(3);half=C('.5');four=C(4)
p,b,q,r,D,B,lam=map(C,['.9077','3.7656','7.9518','-19.3773','149.95','52.53','1.34027255'])
assert (p*b.sq()+q*b+r).l>0
assert (p*b.sq()+two*q*b+three*r).l>0 # c>=0 and c'<=0, as inverse-power numerators monotone

def expneg_upper(x):
 # x is lower endpoint, x>=0. lower Taylor sum using exact downward rounding.
 x=min(max(x,0),64*Q); a=v=Q
 for j in range(1,25):a=a*x//(Q*j);v+=a
 return I(0,-((-Q*Q)//v))

@lru_cache(maxsize=300000)
def A(l,h):
 x=I(l,h);s=x.sq();z=s+b
 # monotonic c(s) tight endpoint evaluation
 def ce(t):
  zz=I(t)+b; return p/zz+q/zz.sq()+r/(zz.sq()*zz)
 c=I(ce(s.h).l,ce(s.l).h)
 cp=-p/z.sq()-two*q/(z.sq()*z)-three*r/z.sq().sq()
 a=three*c+two*s*cp-s*c.sq()-lam*expneg_upper((s*half).l)
 return s,c,a,x*c
@lru_cache(maxsize=300000)
def BB(l,h):
 x=I(l,h);s=x.sq();z=s+B;d=D/z.sq();dp=-two*d/z
 bb=three*d+two*s*dp-s*d.sq()
 return s,d,bb,x*d

# Tail support. First certify the global scalar bounds on A, B and x*c, x*d.
# For x>=30: A >= -2p/x^2-4q/x^4-(p+q/x^2)^2/x^2-lam exp(-x^2/2),
# similarly d tail; use direct formula and discard positive terms.
def a_tail(R):
 s=C(R).sq(); return -two*p/s-four*q/s.sq()-(p+q/s).sq()/s-lam*expneg_upper((s*half).l)
def b_tail(R):
 s=C(R).sq();return -four*D/s.sq()-D.sq()/(s.sq()*s)

def check_scalar():
 # Certify A>=-.025, x*c<=.427, B>=-.0021, x*d<=.129 on [0,60].
 n=0; stack=[(0,60*Q)]
 while stack:
  l,h=stack.pop();s,c,a,xc=A(l,h);w,d,bb,xd=BB(l,h)
  if a.l>=C('-.025').l and xc.h<=C('.427').h and bb.l>=C('-.0021').l and xd.h<=C('.129').h:
   n+=1;continue
  assert h-l>1, (l,h,a,xc,bb,xd)
  m=(l+h)//2;stack.extend([(l,m),(m,h)])
 assert a_tail(60).l>=C('-.025').l
 assert (p/C(60)+q/(C(60)*C(60).sq())).h<=C('.427').h
 assert b_tail(60).l>=C('-.0021').l
 assert (D/(C(60)*C(60).sq())).h<=C('.129').h
 # Tail x>=30, y<=15: r12>=15, x*c<=p/30+q/30^3,
 # d*r12<=D/15^3 (loose but can use monotonic exact d*r12 for r>=15).
 # d*r peaks at sqrt(B/3)<15, so use exact endpoint.
 assert (B/three).h<C(15).sq().l
 def rc(R):return p/C(R)+q/(C(R)*C(R).sq())
 xc=rc(30);yc=rc(15);dz=D*C(15)/(C(15).sq()+B).sq()
 case1=a_tail(30)+C('-.025')+C('-.0021')-xc*C('.427')-dz*(xc+C('.427'))
 # x>=30,y>=15: both small radial slopes.
 case2=a_tail(30)+a_tail(15)+C('-.0021')-xc*yc-C('.129')*(xc+yc)
 assert min(case1.l,case2.l)>=C('-.06').l,(case1,case2)
 return n,case1.l,case2.l

# Work in r1>=r2; triangle domain x,y,z with z=|r1-r2|.
# a(s)=3c+2sc'-sc^2-lam exp(-s/2), b(w)=3d+2wd'-wd^2.
# Drop nonnegative u exp(-w/2); evaluate remaining local energy.
def check_bound(bound='-.06'):
 target=C(bound).l; al=C('-.025').l; bl=C('-.0021').l; xu=C('.427').h; zu=C('.129').h; nodes=leaves=pruned=0; worst=10*Q; depthmax=0
 stack=[(0,30*Q,0,30*Q,0,60*Q,0)]
 while stack:
  xl,xh,yl,yh,zl,zh,depth=stack.pop();nodes+=1;depthmax=max(depthmax,depth)
  if xh<yl or zh<max(0,xl-yh,yl-xh) or zl>xh+yh:pruned+=1;continue
  # narrow triangle inequalities, and x>=y, without removing any feasible point
  xl=max(xl,yl,zl-yh);yl=max(yl,zl-xh,xl-zh);yh=min(yh,xh);zl=max(zl,0,xl-yh,yl-xh);zh=min(zh,xh+yh)
  if xl>xh or yl>yh or zl>zh:pruned+=1;continue
  s,c,a,xc=A(xl,xh);v,e,aa,yc=A(yl,yh);w,d,bb,zd=BB(zl,zh)
  # Verified global scalar envelopes can be intersected with each local interval.
  a=I(max(a.l,al),max(a.h,al));aa=I(max(aa.l,al),max(aa.h,al));bb=I(max(bb.l,bl),max(bb.h,bl))
  xc=I(xc.l,min(xc.h,xu));yc=I(yc.l,min(yc.h,xu));zd=I(zd.l,min(zd.h,zu))
  loc2=a+aa+bb-xc*yc-zd*(xc+yc)
  if loc2.l>=target:
   leaves+=1;worst=min(worst,loc2.l);continue
  dot=(s+v-w)*half;xy=I(xl,xh)*I(yl,yh)
  # dot lies also in [-xy,xy]
  dot=I(max(dot.l,-xy.h),min(dot.h,xy.h)) if max(dot.l,-xy.h)<=min(dot.h,xy.h) else I(-xy.h,xy.h)
  # cross coefficient (c-e)(s-v)<=0, since c is decreasing and x>=y.
  diff=I(max(0,s.l-v.h),max(0,s.h-v.l));ediff=I(max(0,e.l-c.h),max(0,e.h-c.l))
  loc=a+aa+bb-c*e*dot-d*(c+e)*w*half+d*diff*ediff*half
  # alternative bound using Cauchy and completed square
  loc2=a+aa+bb-xc*yc-zd*(xc+yc)
  low=max(loc.l,loc2.l)
  if low>=target:
   leaves+=1;worst=min(worst,low);continue
  widths=(xh-xl,yh-yl,zh-zl);k=max(range(3),key=lambda j:widths[j]);assert widths[k]>1,(xl,xh,yl,yh,zl,zh,low)
  box=[xl,xh,yl,yh,zl,zh,depth+1];i=2*k;m=(box[i]+box[i+1])//2;left=box.copy();right=box.copy();left[i+1]=m;right[i]=m
  stack.append(tuple(right));stack.append(tuple(left))
  if nodes%100000==0:print('progress',nodes,leaves,len(stack),depthmax,flush=True)
 return dict(bound=bound,nodes=nodes,leaves=leaves,triangle_pruned=pruned,max_depth=depthmax,min_leaf_lower_integer=worst,scale=Q)
if __name__=='__main__':
 s,c1,c2=check_scalar();print('scalar',s,c1/Q,c2/Q,flush=True)
 out=check_bound();out.update(scalar_leaves=s,tail_case1_lower_integer=c1,tail_case2_lower_integer=c2,parameters={'p':'.9077','b':'3.7656','q':'7.9518','r':'-19.3773','D':'149.95','B':'52.53','lambda':'1.34027255'},nonnegative_pair_repulsion_dropped=True)
 root=Path(__file__).resolve().parents[1];(root/'verification/v12/TRIMER_LOWER.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
