#!/usr/bin/env python3
"""Exact R24 regressions. Integer cyclotomic/quotient arithmetic and rational intervals.
No numerical solver; no universal existence inference."""
from fractions import Fraction as F
from itertools import product
from math import gcd,lcm
from pathlib import Path
import json
import sympy as s
from sympy.polys.rings import ring
from sympy import ZZ

# Independent exact sector sums using CRT product displacement operators.
checks=[]
for m,n in [(2,3),(2,5),(2,7),(3,4),(3,5),(4,5)]:
 d=m*n; assert gcd(m,n)==1
 L=lcm(d,4); R,q=ring('q',ZZ); X=s.Symbol('X'); phi=R.from_expr(s.cyclotomic_poly(L,X).subs(X,s.Symbol('q')))
 red=lambda a:R(a).rem(phi)
 conj=lambda a:red(sum(c*q**((-k[0])%L) for k,c in a.terms()))
 def norm2(a):return red(a*conj(a))
 def rat(a):
  a=red(a); assert all(k==(0,) for k,c in a.terms()),a
  return F(int(a.get((0,),0)))
 for trial in range(2):
  w={(j,k):red(((2*j+3*k+trial)%7-3)+q**(L//4)*((j*j+2*k+2*trial)%5-2)) for j in range(m) for k in range(n)}
  N=rat(sum(norm2(a) for a in w.values()));assert N>0
  SS=[R.zero for _ in range(3)];TT=[R.zero for _ in range(3)]
  for a,b,c,e in product(range(m),range(m),range(n),range(n)):
   if not(a or b or c or e):continue
   A=bool(a or b);B=bool(c or e);sector=2 if A and B else (0 if A else 1)
   O=red(sum(conj(w[((j+a)%m,(k+c)%n)])*w[j,k]*q**((L//m*b*j+L//n*e*k)%L) for j,k in w))
   X2=norm2(O);SS[sector]+=X2;TT[sector]+=red(X2*X2)
  S=[rat(a)/N**2 for a in SS];T=[rat(a)/N**4 for a in TT]
  A=m*m-1;B=n*n-1;counts=[A,B,A*B];eta=F(1,d+1)
  muA=rat(sum(norm2(red(sum(w[j,k]*conj(w[l,k]) for k in range(n)))) for j in range(m) for l in range(m)))/N**2
  muB=rat(sum(norm2(red(sum(w[j,k]*conj(w[j,l]) for j in range(m)))) for k in range(n) for l in range(n)))/N**2
  assert muA==muB;mu=muA
  assert S==[m*mu-1,n*mu-1,d+1-(m+n)*mu]
  assert sum(S)==d-1
  V=sum(t-2*eta*z+c*eta**2 for t,z,c in zip(T,S,counts))
  centered=[t-z*z/c for t,z,c in zip(T,S,counts)];assert min(centered)>=0
  K=F(2*d*(d+1),A*B);mustar=F(m+n,d+1)
  assert V==sum(centered)+K*(mu-mustar)**2
  checks.append({'m':m,'n':n,'trial':trial,'purity':str(mu),'variance':str(V),'purity_defect':str(K*(mu-mustar)**2),'overlaps':d*d-1})
print('PASS:',len(checks),'exact CRT sector decompositions;',sum(a['overlaps'] for a in checks),'nonidentity overlaps')

# Sign-isolation for arithmetic unit pair: reciprocal quartic, incompatible traces.
x=s.Symbol('x'); f=s.Poly(x*x-x-3,x);g=s.Poly(x**4-x**3-x*x-x+1,x)
assert s.expand(x*x*f.as_expr().subs(x,x+1/x))==g.as_expr()
assert f.count_roots(-2,-1)==1 and f.count_roots(2,3)==1 and f.count_roots(-2,2)==1
assert s.expand(f.as_expr().subs(x,1-x))==f.as_expr()
print('PASS: reciprocal unit pair individual good places 1,1; common good places 0')

# Algebraic d=14 entangled trial from the exact d=2 and R21 d=7 fiducials.
R,r,t,i=ring('r,t,i',ZZ);mods=[r*r-3,t**4+2*t**3+t*t+2*t+1,i*i+1]
red=lambda a:R(a).rem(mods)
conj=lambda a:red(sum(c*(-1)**k[2]*r**k[0]*t**k[1]*i**k[2] for k,c in a.terms()))
def norm2(a):return red(a*conj(a))
b=-t**3-2*t*t-t-2
X=[1+r,1+i];U=[-1+i,1+r];Y=[R.one,b,b,t,b,t,t];W=[t,R.zero,R.zero,-R.one,R.zero,R.zero,R.zero]
assert red(sum(conj(a)*b for a,b in zip(X,U)))==0
assert red(sum(conj(a)*b for a,b in zip(Y,W)))==0
P=[red(X[j%2]*Y[j%7]) for j in range(14)]
z=[red(2*P[j]-U[j%2]*W[j%7]) for j in range(14)]
def moment(z):
 d=len(z);zb=[conj(v) for v in z];N=red(sum(norm2(v) for v in z));S=R.zero
 for a,b in product(range(d),repeat=2):
  C=red(sum(z[j]*zb[(j+a)%d]*zb[(j+b)%d]*z[(j+a+b)%d] for j in range(d)))
  S+=norm2(C)
 return red(N**4),red(d*S)
D0,M0=moment(P);assert red(3*M0-7*D0)==0
D,M=moment(z)
# Isolate the physical real roots by exact rational bisection (no floating signs).
f=s.Poly(x**4+2*x**3+x*x+2*x+1,x);assert f.count_roots(-2,-1)==1

def bisect(fn,a,b,steps=100):
 a=F(a);b=F(b);fa=fn(a);fb=fn(b);assert fa*fb<0
 for _ in range(steps):
  mid=(a+b)/2;fm=fn(mid);assert fm
  if fm*fa>0:a=mid;fa=fm
  else:b=mid;fb=fm
 return a,b
ri=bisect(lambda x:x*x-3,1,2);ti=bisect(lambda x:x**4+2*x**3+x*x+2*x+1,-2,-1)
def imul(A,B):
 vs=[a*b for a in A for b in B];return min(vs),max(vs)
def ipow(A,k):
 Z=(F(1),F(1))
 for _ in range(k):Z=imul(Z,A)
 return Z
def enclosure(p):
 lo=hi=F(0)
 for (a,b,c),v in red(p).terms():
  assert c==0
  z=imul(imul(ipow(ri,a),ipow(ti,b)),(F(int(v)),F(int(v))))
  lo+=z[0];hi+=z[1]
 return lo,hi
assert enclosure(D)[0]>0
# V = M/D - 28/15; exact strict 0.322 < V < 0.323.
low=red(15000*M-(28000+15*322)*D);high=red((28000+15*323)*D-15000*M)
assert enclosure(low)[0]>0 and enclosure(high)[0]>0
print('PASS: exact d=14 product moment 7/3; entangled trial 322/1000 < V < 323/1000')
# Full d8 field embedding partition is analytic; verify polynomial facts and defect relation.
ft=s.Poly(x**4-4*x*x-1,x);fq=s.Poly(x**8+1,x)
assert ft.is_irreducible and fq.is_irreducible
assert ft.count_roots(-3,3)==2
assert s.rem( (-4*x*x)**2-(-4*x*x)*(1+x*x)**2-(1+x*x)**4,ft.as_expr(),x)==0
print('PASS: d=8 field polynomials and imaginary-place golden-ratio defect equation')
record={'crt_cases':checks,'crt_overlap_count':sum(a['overlaps'] for a in checks),'arithmetic_pair':{'trace_polynomial':'x^2-x-3','unit_polynomial':'x^4-x^3-x^2-x+1','individual_good_places':[1,1],'common_good_places':0},'d14':{'vector':'z_j=2 X[j mod 2]Y[j mod 7]-U[j mod 2]W[j mod 7]','norm_denominator_polynomial':str(D),'moment_numerator_polynomial':str(M),'variance_interval':['322/1000','323/1000'],'product_variance':'7/15','r_interval':list(map(str,ri)),'t_interval':list(map(str,ti)),'strict_comparison_lower_enclosure':list(map(str,enclosure(low))),'strict_comparison_upper_enclosure':list(map(str,enclosure(high)))},'d8':{'field_degree':32,'physical_embeddings':16,'nonphysical_embeddings':16,'status':'analytic disjointness and R22 identities; polynomial regression'}}
Path('certificates/r24_exact.json').write_text(json.dumps(record,indent=2)+'\n')
