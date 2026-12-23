#!/usr/bin/env python3
"""R21 exact quotient-ring, finite-field and cyclic cubic-phase regressions.
Finite tests supplement, not replace, the arbitrary-d analytic proofs.
"""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json, math
import sympy as s
from sympy.polys.rings import ring
from sympy import ZZ
R,t=ring('t',ZZ)
f=t**4+2*t**3+t**2+2*t+1
b=-t**3-2*t**2-t-2
v=[R(1),b,b,t,b,t,t];N=sum(x*x for x in v)
assert f.evaluate(t,-2)==1 and f.evaluate(t,-1)==-1
for p in range(7):
 for k in range(7):
  C=sum(v[j]*v[(j+p)%7]*v[(j+k)%7]*v[(j+p+k)%7] for j in range(7))
  assert (8*C-(int(p==0)+int(k==0))*N*N).rem([f])==0,(p,k)
print('PASS: d=7 real polynomial fiducial, all 49 exact quartic identities')
prime=23
roots=[a for a in range(prime) if (a**4+2*a**3+a*a+2*a+1)%prime==0]
assert roots==[7,9,10,18]
def rank(A):
 A=[[a%prime for a in row] for row in A];r=0
 for j in range(len(A[0])):
  k=next((k for k in range(r,len(A)) if A[k][j]),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r];q=pow(A[r][j],-1,prime);A[r]=[a*q%prime for a in A[r]]
  for k in range(r+1,len(A)):
   q=A[k][j];A[k]=[(x-q*y)%prime for x,y in zip(A[k],A[r])]
  r+=1
 return r
rank_records=[]
for a in roots:
 B=(-a**3-2*a*a-a-2)%prime;v0=[1,B,B,a,B,a,a];N0=sum(x*x for x in v0)%prime;assert N0
 A=[]
 for p in range(7):
  for k in range(7):
   r=[0]*7;i=[0]*7;C=0
   for j in range(7):
    ix=[j,(j+p)%7,(j+k)%7,(j+p+k)%7];C+=math.prod(v0[q] for q in ix)
    for l,q in enumerate(ix):
     term=8*math.prod(v0[ix[m]] for m in range(4) if m!=l)
     r[q]+=term;i[q]+=term*(1 if l in (0,3) else -1)
   h=int(p==0)+int(k==0);assert (8*C-h*N0*N0)%prime==0
   A.append([r[j]-4*h*N0*v0[j] for j in range(7)]+[0]*7);A.append([0]*7+i)
 rr=rank(A);assert rr==12
 rank_records.append({'c':a,'b':B,'norm_mod_23':N0,'rank':rr})
print('PASS: d=7 full real Jacobian rank 12 at all 4 reduced roots modulo 23')
# Independent exact polynomial reduction for the cubic phase Gram identity.
x=s.Symbol('x'); records=[];checks=0
for d in range(2,33):
 g=math.gcd(d,2);r=g*(d+1)//2;sum_sq=0;counts=[]
 # Remainder of each root-of-unity monomial in Q[x]/Phi_d.
 phi=s.Poly(s.cyclotomic_poly(d,x),x,domain='ZZ')
 rem=[]
 for j in range(d):
  P=s.Poly(x**j,x,domain='ZZ').rem(phi);rem.append(tuple(int(P.nth(k)) for k in range(phi.degree())))
 for e in range(g):
  groups=Counter((6*j*(j-e))%d for j in range(d));counts.append(sorted(groups.values()));sum_sq+=sum(m*m for m in groups.values())
  exp=[[((j+t)**3+(e-j+t)**3)%d for t in range(d)] for j in range(d)]
  for j in range(d):
   for k in range(d):
    actual=[0]*phi.degree()
    for t in range(d):
     rr=rem[(exp[j][t]-exp[k][t])%d];actual=[a+b for a,b in zip(actual,rr)]
    predicted=[d*a for a in rem[(exp[j][0]-exp[k][0])%d]] if (6*(j*(j-e)-k*(k-e)))%d==0 else [0]*phi.degree()
    assert actual==predicted,(d,e,j,k);checks+=1
  fixed=sum((2*j-e)%d==0 for j in range(d));assert len(groups)<=(d+fixed)//2
 V=F(sum_sq,g*d)-F(2*d,d+1);assert V>=0
 if d>=5 and s.isprime(d):assert V==F(d-1,d*(d+1))
 n=2*d+2*g*d*d;m=1+2*d+8*g*d*d;H=128*(d+1)**4
 assert H>=max(2*n+2*m,32*g*d*d,16*(d+1)*d*d+8,4*d*(d+1)+2)
 records.append({'d':d,'multiplicities':counts,'variance_exact':str(V),'critical_real_variables':n,'constraint_count_upper':m,'height':H})
print(f'PASS: {checks} exact cyclotomic cubic-phase Gram entries, dimensions 2..32; height bounds')
out={'dimension_7':{'polynomial':str(f),'b':str(b),'real_root_interval':[-2,-1],'quartic_identities':49,'modular_prime':prime,'rank_records':rank_records,'characteristic_zero_rank':12},'cubic_phase':{'exact_gram_checks':checks,'records':records},'scope':'Finite exact regressions; no universal SIC existence claim.'}
(Path(__file__).resolve().parents[1]/'certificates/r21_exact.json').write_text(json.dumps(out,indent=2)+'\n')
