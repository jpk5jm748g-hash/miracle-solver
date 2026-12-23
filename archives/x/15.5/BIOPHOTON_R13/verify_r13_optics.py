#!/usr/bin/env python3
"""Certified planar Maxwell single-layer minimax at finite NA (all thicknesses).
Directed fixed-point integer intervals; no RNG or specialized solver.
"""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import json, sys, platform, math
P=Path(__file__).resolve().parent; S=10**14
ceil=lambda a,b:-((-a)//b)
class I:
 def __init__(self,l,h):assert l<=h;self.l=l;self.h=h
 @classmethod
 def rational(cls,x):
  x=F(x);return cls(x.numerator*S//x.denominator,ceil(x.numerator*S,x.denominator))
 def __add__(a,b):
  b=iv(b);return I(a.l+b.l,a.h+b.h)
 __radd__=__add__
 def __neg__(a):return I(-a.h,-a.l)
 def __sub__(a,b):return a+-iv(b)
 def __rsub__(a,b):return iv(b)+-a
 def __mul__(a,b):
  b=iv(b);p=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h];return I(min(p)//S,ceil(max(p),S))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=iv(b);assert b.l>0
  p=[(x*S,y) for x in [a.l,a.h] for y in [b.l,b.h]];return I(min(x//y for x,y in p),max(ceil(x,y) for x,y in p))
 def sq(a):
  l=0 if a.l<=0<=a.h else min(a.l*a.l,a.h*a.h);h=max(a.l*a.l,a.h*a.h);return I(l//S,ceil(h,S))
 def sqrt(a):
  assert a.l>=0;l=isqrt(a.l*S);h=isqrt(a.h*S);return I(l,h if h*h==a.h*S else h+1)
 def bounds(a):return [str(F(a.l,S)),str(F(a.h,S))]
def iv(x):return x if isinstance(x,I) else I.rational(x)
def cos_pt(x):
 # x is exact endpoint of directed interval, 0<=x<=2; alternate terms decrease from n>=1.
 assert 0<=x<=2*S
 xx=I(x,x).sq();term=iv(1);v=term
 for n in range(1,15):
  term=term*xx/((2*n)*(2*n-1));v=v+term if n%2==0 else v-term
 # partial sum n=14 is upper; n=15 is lower.
 tail=term*xx/(30*29)
 return I(v.l-tail.h,v.h)
def cos2(x):
 # cos decreases on [0,2] (inside [0,pi]); endpoints enclose all angles.
 c=I(cos_pt(x.h).l,cos_pt(x.l).h).sq();return I(max(0,c.l),min(S,c.h))
def g(x,p,pol):
 ns=[iv(1),iv(F(3,2)),iv(F(9,4))];ys=[(a-x).sqrt() for a in ns]
 if pol=='TM':ys=[a/b for a,b in zip(ns,ys)]
 y0,yc,ys=ys; prod=y0*ys; a=(y0-ys).sq()/(4*prod);b=(yc.sq()-prod).sq()/(4*prod*yc.sq())
 delta=p*((iv(F(3,2))-x)/F(3,2)).sqrt();c=cos2(delta)
 # a>=b by ordered admittances (both polarizations), so g=b+(a-b)*cos².
 ab=a-b;ab=I(max(0,ab.l),ab.h);return b+ab*c
def reflect(g):
 # Monotone g/(1+g) with nonnegative endpoints.
 assert g.l>=0
 return I(g.l*S//(S+g.l),ceil(g.h*S,S+g.h))
p=iv(F(17920158,10**7));piL=F(333,106);piU=F(355,113)
assert F(p.l,S)>piU/2 and F(p.h,S)<piL
r=((iv(F(101,100)))/F(3,2)).sqrt();assert F((p*r).h,S)<piL/2
# Lower bound on every p in [0,pi]: normal endpoint for p>=candidate,
# and TE NA-edge endpoint for p<=candidate. Higher orders dominated by first.
end0=reflect(g(iv(0),p,'TE'));end1=reflect(g(iv(F(49,100)),p,'TE'));L=min(end0.l,end1.l)
# Verify thickness tolerance bounds using rational pi/n upper.
nc=iv(F(3,2)).sqrt();tols={450:F(18,1000),550:F(15,1000),650:F(12,1000)}
assert all(2*piU*F(nc.h,S)/lam<=e for lam,e in tols.items())
# Adaptive interval search: initial 256 intervals, recursively split only
# intervals whose upper bound is not yet within target from known lower.
# All splits in exact fixed-point x; endpoints overlap, cover [0,.49].
def upper(p,goal=None,depth_limit=20):
 n=256;X=int(F(49,100)*S);stack=[(i*X//n,(i+1)*X//n,0) for i in range(n)];maxval=[0,0];num=0;maxdepth=0
 while stack:
  l,h,depth=stack.pop();x=I(l,h);v=[reflect(g(x,p,pol)).h for pol in ['TE','TM']];num+=1;maxdepth=max(depth,maxdepth)
  if goal is not None and max(v)>goal and depth<depth_limit and h-l>1:
   m=(l+h)//2;stack.extend([(l,m,depth+1),(m,h,depth+1)])
  else:
   maxval=[max(a,b) for a,b in zip(maxval,v)]
 return maxval,num,maxdepth
# Requested absolute optimality gap 1e-6 in power reflectance.
# Bound all interval endpoints and check the final worst value against target.
U,N,depth=upper(p,L+int(F(1,10**6)*S));assert max(U)-L<=S//10**6
# thickness variation bounds: use interval phase, and a fixed 4096 x bins;
# no optimization claim for manufacturing-tolerance cases.
def robust(pinterval,n=4096):
 X=int(F(49,100)*S);ans=[0,0]
 for i in range(n):
  x=I(i*X//n,(i+1)*X//n);ans=[max(v,reflect(g(x,pinterval,pol)).h) for v,pol in zip(ans,['TE','TM'])]
 return ans
rob=[]
for lam,tol in tols.items():
 a=iv(tol);v=robust(I(p.l-a.h,p.h+a.h));rob.append({'nm':lam,'phase_error_bound':str(tol),'nominal_thickness_nm_display':float(F(p.l,S))*lam/(2*math.pi*math.sqrt(1.5)), 'worst_reflectance_upper_exact':str(F(max(v),S)),'worst_reflectance_upper':max(v)/S})
res=dict(environment={'python':sys.version,'platform':platform.platform()},fixed_scale=S,na_squared='49/100',candidate_phase=str(F(p.l,S)),normal_R_interval=end0.bounds(),edge_TE_R_interval=end1.bounds(),global_minimax_reflectance_lower_exact=str(F(L,S)),global_minimax_reflectance_upper_exact=str(F(max(U),S)),lower=L/S,upper=max(U)/S,global_gap=(max(U)-L)/S,certified_min_transmission=1-max(U)/S,angle_intervals_evaluated=N,max_subdivision_depth=depth,thickness_tolerance_plus_minus_1nm=rob,scope='Lossless nondispersive planar air / sqrt(3/2) / 3/2 single film, both polarizations, NA<=0.7, independent monochromatic layers; all nonnegative film thicknesses. No full relay optimization.')
(P/'results_r13_optics.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
