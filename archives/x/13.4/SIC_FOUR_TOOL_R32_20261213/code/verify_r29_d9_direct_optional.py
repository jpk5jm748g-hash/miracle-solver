#!/usr/bin/env python3
"""Re-certify a published d=9 fiducial in a triangular rational quotient.
Source: Appleby et al., arXiv:1102.1268v2, eqs. 25-27,60-61,66-74,84.
No floating-point decision, no irreducibility assumption. Actual complex
roots exist by positive real radicands and unit-norm cube root identities.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from fractions import Fraction
from pathlib import Path
import json, platform, sympy
ROOT=Path(__file__).resolve().parents[1]

def main():
 R,z4,z3,w,b3,b1,s5,s3,i=ring('z4,z3,w,b3,b1,s5,s3,i',QQ)
 zero=R.zero; one=R.one
 a=(5-5*s3+3*s5+s3*s5)/40
 c=(1-2*a)/6
 f=[b3**2-(-1+20*a-60*a*a)/180,b1**2-(1-10*a*a)/30,s5**2-5,s3**2-3,i**2+1]
 # Make every triangular relation fully reduced in lower generators.
 for j in range(len(f)-2,-1,-1): f[j]=f[j].rem(f[j+1:])
 def red(x): return R(x).rem(f)
 def mul(x,y): return red(x*y)
 def powr(x,n):
  y=one
  while n:
   if n&1:y=mul(y,x)
   n//=2
   if n:x=mul(x,x)
  return y
 def star0(x): return red(x.compose(i,-i))
 def inv0(x):
  x=red(x)
  assert x
  for g in (b3,b1,s5,s3,i):
   idx=R.gens.index(g)
   if any(e[idx] for e in x):
    y=red(x.compose(g,-g));norm=mul(x,y)
    assert all(not e[idx] for e in norm)
    ans=mul(y,inv0(norm)); assert mul(ans,x)==one
    return ans
  assert all(not any(e) for e in x)
  return R(one/x.get((0,)*8))
 def div(x,y): return mul(x,inv0(y))
 p=[red(a+b1),red(a-b1),red(c+b3),red(c-b3)]
 # Rational interval arithmetic proves p_j and radicands positive for selected positive roots.
 # The following bounds are evaluated using integer square roots at scale 10**12.
 # The exact interval test below does not require computing square roots numerically.
 from math import isqrt
 class I:
  def __init__(self,l,h=None):self.l=Fraction(l);self.h=Fraction(l if h is None else h)
  def __add__(self,o):
   if not isinstance(o,I):o=I(o)
   return I(self.l+o.l,self.h+o.h)
  __radd__=__add__
  def __neg__(self):return I(-self.h,-self.l)
  def __sub__(self,o):return self+-o
  def __rsub__(self,o):return -self+o
  def __mul__(self,o):
   if not isinstance(o,I):o=I(o)
   v=[self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h];return I(min(v),max(v))
  __rmul__=__mul__
  def __truediv__(self,o):return self*Fraction(1,o)
  def sqrt(self):
   assert self.l>0
   scale=10**12
   lo=isqrt(self.l.numerator*scale**2//self.l.denominator)
   hi=isqrt(self.h.numerator*scale**2//self.h.denominator)+1
   return I(Fraction(lo,scale),Fraction(hi,scale))
 S3=I(3).sqrt();S5=I(5).sqrt();A=(5-5*S3+3*S5+S3*S5)/40;C=(1-2*A)/6
 B=((1-10*A*A)/30).sqrt();E=((-1+20*A-60*A*A)/180).sqrt()
 P=[A+B,A-B,C+E,C-E];assert all(v.l>0 for v in P)
 assert red(p[0]+p[1]+3*p[2]+3*p[3])==one
 # e0 = original z1*conj(z2), from eq.72. Fix gauge by rescaling z1 to 1.
 e0=div(s3*(c*c-b3*b3)*(s3*b3-i*c),4*c*b3)
 assert mul(e0,star0(e0))==mul(p[0],p[1])
 z2=div(star0(e0),p[0]); u=one; v=z2
 pscaled=[div(x,p[0]) for x in p]
 assert mul(v,star0(v))==pscaled[1]
 # Eq.84 for the two cubes, with the common homogeneous scaling accounted for.
 aa=div(u*u+u*v+v*v,star0(u+v))
 bb=div(i*(u*u-u*v+v*v),s3*star0(u-v))
 c3=red(-pscaled[2]*(aa+bb)/2);c4=red(-pscaled[3]*(aa-bb)/2)
 for h,m in [(c3,pscaled[2]),(c4,pscaled[3])]: assert mul(h,star0(h))==powr(m,3)
 # Add two cube roots and omega (primitive ninth root). Choose any cube root of c3,c4;
 # omega is the root exp(2pi i/9) of w^3=(-1+i sqrt(3))/2.
 f[:0]=[z4**3-c4,z3**3-c3,w**3-(-1+i*s3)/2]
 zw3=mul(div(star0(c3),powr(pscaled[2],2)),z3*z3)
 zw4=mul(div(star0(c4),powr(pscaled[3],2)),z4*z4)
 assert mul(z3,zw3)==pscaled[2] and mul(z4,zw4)==pscaled[3]
 wp=[powr(w,k) for k in range(9)]
 assert powr(w,9)==one and wp[3]!=one
 def star(x):
  # termwise conjugation avoids sequential substitutions interfering.
  ans=zero; gp=[zw4,zw3,wp[8],b3,b1,s5,s3,-i]
  for ex,co in x.items():
   term=R(co)
   for j,e in enumerate(ex):
    if e:term=mul(term,powr(gp[j],e))
   ans=red(ans+term)
  return ans
 # Coefficients in the published phase-permutation basis (eq.60).
 zz={(r,s):zero for r in range(3) for s in range(3)}
 zz.update({(1,1):-wp[7],(2,2):mul(-v,w),(0,2):mul(z3,wp[6]),(1,0):z3,(2,1):mul(z3,wp[8]),(0,1):mul(z4,wp[6]),(2,0):z4,(1,2):mul(z4,wp[5])})
 # Transform to ordinary shift-clock coordinates, omitting common 1/sqrt3.
 zs=[red(sum((mul(zz[r,s],wp[(-3*t*r)%9]) for r in range(3)),zero)) for t in range(3) for s in range(3)]
 cs=[star(x) for x in zs];N=red(sum((mul(x,y) for x,y in zip(zs,cs)),zero));N2=mul(N,N)
 assert N==mul(3,inv0(p[0]))
 # Verify every standard-basis squared Weyl overlap (the global displacement phase cancels).
 checks=0
 for p0 in range(9):
  for q in range(9):
   amp=red(sum((mul(mul(cs[(j+p0)%9],zs[j]),wp[(q*j)%9]) for j in range(9)),zero))
   ampbar=red(sum((mul(mul(zs[(j+p0)%9],cs[j]),wp[(-q*j)%9]) for j in range(9)),zero))
   assert red(10*mul(amp,ampbar)-(10 if (p0,q)==(0,0) else 1)*N2)==zero,(p0,q)
   checks+=1
  print('d9 direct overlap row',p0,'PASS',flush=True)
 # Independent direct quartic check, no roots of unity in target equation.
 quartic=0
 for p0 in range(9):
  for k in range(9):
   v=red(sum((mul(mul(zs[j],cs[(j+p0)%9]),mul(cs[(j+k)%9],zs[(j+p0+k)%9])) for j in range(9)),zero))
   assert red(10*v-(int(p0==0)+int(k==0))*N2)==zero,(p0,k)
   quartic+=1
 # Record defining relations and standard-basis vectors as exact rational polynomials.
 rec={'source':'Appleby et al., arXiv:1102.1268v2 equations 25-27,60,66-74,84; positive b1,b3 and s0=+1, gauge z1=1','environment':{'python':platform.python_version(),'sympy':sympy.__version__},'variables':[str(g) for g in R.gens],'monic_relations':[str(x) for x in f], 'standard_basis_unnormalized':[str(x) for x in zs], 'norm':str(N),'positive_probability_intervals':[[str(x.l),str(x.h)] for x in P], 'direct_weyl_overlaps':checks,'quartic_correlations':quartic,'scope':'Exact known d9 witness; normalization by positive square root. No external solver. No novelty claim for d9 existence.'}
 (ROOT/'certificates'/'r29_d9_direct_optional.json').write_text(json.dumps(rec,indent=2)+'\n');print('PASS d9',checks,quartic,flush=True)
if __name__=='__main__':main()
