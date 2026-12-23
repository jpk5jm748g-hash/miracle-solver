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
 # Verify the published three groups of independent SIC equations without
 # expanding the cube roots. All operations are exact in the smaller base ring.
 f[:0]=[w**3-(-1+i*s3)/2]
 wp=[powr(w,k) for k in range(9)]
 def star(x):return red(red(x.compose(i,-i)).compose(w,wp[8]))
 assert powr(w,9)==one
 # Group 1: eq. 66, directly in normalized probabilities.
 assert red(p[0]**2+p[1]**2-p[0]*p[1]-QQ(1,10))==zero
 assert red(3*p[2]**2+3*p[3]**2+3*p[2]*p[3]-p[2]-p[3]+QQ(1,10))==zero
 # Group 2: eq. 71; e0 in the original normalization.
 e1=mul(i*s3*wp[2],p[2]);e2=mul(-i*s3*wp[7],p[3])
 assert red(sum((mul(e,star(e)) for e in (e0,e1,e2)),zero)-QQ(1,10))==zero
 assert red(mul(e0,star(e1))+mul(e1,star(e2))+mul(e2,star(e0)))==zero
 # Group 3: equations 79-80; multiply the latter by 1/(z3*z4).
 # This removes both cube roots using |z_j|^2=P_j and z_j^3=c_j.
 # z1=1, z2=v, ||z||^2=1/p1 in this gauge.
 inv3=inv0(pscaled[2]);inv4=inv0(pscaled[3]);target=mul(inv0(p[0]),inv0(p[0]))/10
 for k in range(3):
  exp=5*(3*k+2)%9;A=red(one+wp[exp]+wp[-exp%9]);t=wp[(5*(6*k-5))%9];ti=wp[(-5*(6*k-5))%9]
  B=red(mul(t,star0(u))+mul(ti,star0(v)));C=red(mul(t,u)+mul(ti,v))
  lhs=red(mul(mul(A,A),mul(pscaled[2],pscaled[3]))+mul(mul(B,star(B)),pscaled[2])+mul(mul(C,star(C)),pscaled[3]))
  assert lhs==target,(k,'norm')
  lhs=red(-mul(mul(A,star(B)),mul(star0(c3),inv3))+mul(B,star(C))-mul(mul(A,C),mul(star0(c4),inv4)))
  assert lhs==zero,(k,'cross')
  print('d9 group3',k,'PASS',flush=True)
 # Verify the group representatives cover exactly every nonzero WH label under A and inversion.
 reps=[(0,3),(3,6)]+[(3*j+1,6*j+2) for j in range(3)]+[(3*j,6*j+3*k+1) for j in range(3) for k in range(3)]
 # The 14 representatives in the three groups (the paper counts 15 before eliminating redundant equation).
 # The two distinct fixed-label orbits and all six-element orbits give the exact partition.
 def orbit(a):
  out=set();p0,q0=a[0]%9,a[1]%9
  for _ in range(3):
   out.add((p0,q0));out.add((-p0%9,-q0%9));p0,q0=-q0%9,(p0-q0)%9
  return out
 orbits=[orbit(a) for a in reps]
 assert len(set.union(*orbits))==80 and sum(map(len,orbits))==80,(len(set.union(*orbits)),list(map(len,orbits)))
 # Verify the phase-permutation symmetry of the stated vector directly, without cube-root expansions.
 # In the ordinary basis the Zauner operator CF acts by a monomial matrix in the (r,s) basis.
 # Its coefficients are obtained from a finite Fourier sum; the common scalar is removed.
 # For this d=9 source Eq.60, use U_A=CF (omega phase convention).
 # (3*sqrt(9)) * <r',s'|CF|r,s> = sum_{t,u} omega^{3t*r' +5(3t+s')^2+(3t+s')*(3u+s)-3u*r}.
 # Source may use another scalar-equivalent Zauner lift; check the actual eigenray with its basis coefficients.
 basis=[(r,s) for r in range(3) for s in range(3)]
 # Store phase exponent and amplitude label. A common minus sign is recorded separately.
 spec={(1,1):(0,7,-1),(2,2):(1,1,-1),(0,2):(2,6,1),(1,0):(2,0,1),(2,1):(2,8,1),(0,1):(3,6,1),(2,0):(3,0,1),(1,2):(3,5,1)}
 # Build the unnormalized conjugated Clifford in the phase-permutation basis.
 # Each nonzero entry must equal a common unit phase times 9 (normalization omitted).
 U={}
 for rp,sp in basis:
  for r,ss in basis:
   z=red(sum((wp[(3*t*rp+5*(3*t+sp)**2+(3*t+sp)*(3*u+ss)-3*u*r)%9] for t in range(3) for u in range(3)),zero))
   if z:U[(rp,sp),(r,ss)]=z
 assert len(U)==9
 phases=[]
 for (out,inp),fac in U.items():
  if inp not in spec:assert out not in spec;continue
  lab,e,sgn=spec[inp];lab2,e2,sgn2=spec[out];assert lab==lab2
  phases.append(red(mul(fac,wp[(e-e2)%9])*sgn*sgn2))
 assert len(phases)==8 and all(x==phases[0] for x in phases)
 rec={'source':'Appleby et al., arXiv:1102.1268v2 eqs.25-27,60,66-74,84; positive b1,b3 and s0=+1, gauge z1=1','environment':{'python':platform.python_version(),'sympy':sympy.__version__},'variables':[str(g) for g in R.gens],'base_relations':[str(x) for x in f], 'z2':str(v),'z3_cube':str(c3),'z4_cube':str(c4),'scaled_probability':[str(x) for x in pscaled],'positive_probability_intervals':[[str(x.l),str(x.h)] for x in P],'group1_equations':2,'group2_fourier_equations':2,'group3_fourier_equations':6,'covered_nonidentity_labels':80,'representative_orbit_sizes':list(map(len,orbits)),'zauner_phase_matrix_nonzero_entries':len(U),'scope':'Exact known d9 witness, positive norm and all three groups certified; all 80 nonidentity overlaps via Fourier and proved order-three symmetry. No external solver.'}
 (ROOT/'certificates'/'r29_d9_exact.json').write_text(json.dumps(rec,indent=2)+'\n');print('PASS d9 80 by orbit reduction',flush=True)
if __name__=='__main__':main()
