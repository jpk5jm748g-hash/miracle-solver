#!/usr/bin/env python3
"""Grassl, ENDM 20 (2005), p.158 Table 2: exact quartic verification.
Use integer polynomial arithmetic reduced by monic triangular relations.
The chosen embedding has all four radicals positive and i=+sqrt(-1).
"""
from sympy.polys.rings import ring
from sympy import ZZ
import json
from pathlib import Path
R,t,u,a,b,i=ring('t,u,a,b,i',ZZ)
G=[t*t-b+1,u*u-b-3,a*a-2,b*b-13,i*i+1]
def red(p): return R(p).rem(G)
def cj(p): return R.from_dict({m:(-1)**m[-1]*c for m,c in p.items()})
def mul(p,q):return red(p*q)
h=a*b
A=((h+a-b-1)*t+(h-5*a-2*b+10))*u
B=((-h-3*a+2*b+6)*t+4*a-4)
C=((-b-1)*t+h-5*a)*u
D=(h+3*a)*t+4
E=((4*a-4)*t-4*a+8)*u
F=(-4*t-4*a)*u
H=((h-a-b+1)*t+2*a-4)*u
I=(-2*a+4)*t+2*h+2*a-2*b-2
J=((-b+1)*t+2*a)*u
K=2*a*t+2*b+2
v=list(map(red,[16,(A+B)*i+C+D,
 ((4*a-8)*t-4*h-4*a+4*b+4)*i,
 (E+8*a-8)*i+F+8,
 (-2*h-6*a)*t-8,
 (H+I)*i+J+K,
 (16*a-16)*i,
 (A-B)*i+C-D,
 -4*a*t-4*b-4,
 (E-8*a+8)*i+F-8,
 ((2*h+6*a-4*b-12)*t-8*a+8)*i,
 (H-I)*i+J-K]))
w=list(map(cj,v));N=red(sum(mul(x,y) for x,y in zip(v,w)))
N2=mul(N,N)
for p in range(12):
 for k in range(12):
  Cpk=red(sum(mul(mul(v[j],w[(j+p)%12]),mul(w[(j+k)%12],v[(j+p+k)%12])) for j in range(12)))
  assert red(13*Cpk-(int(p==0)+int(k==0))*N2)==0,(p,k,red(13*Cpk-(int(p==0)+int(k==0))*N2))
# Exact modular real Jacobian rank check. All radical root assignments are tested.
from sympy import primerange
for prime in primerange(29,20000):
 if prime%4!=1:continue
 roots=lambda x:[j for j in range(prime) if (j*j-x)%prime==0]
 aa,bb,ii=roots(2),roots(13),roots(-1)
 if len(aa)==len(bb)==len(ii)==2 and all(len(roots(B-1))==len(roots(B+3))==2 for B in bb):
  break
else:raise RuntimeError('split prime not found')

def rank(A):
 A=[list(row) for row in A];r=0
 for j in range(len(A[0])):
  k=next((k for k in range(r,len(A)) if A[k][j]%prime),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r]; inv=pow(A[r][j]%prime,-1,prime); A[r]=[x*inv%prime for x in A[r]]
  for k in range(r+1,len(A)):
   c=A[k][j]%prime
   if c:A[k]=[(x-c*y)%prime for x,y in zip(A[k],A[r])]
  r+=1
 return r

def coords(pt):
 xy=[]
 for f in v:
  q=[0,0]
  for m,c in f.items():
   val=int(c)
   for e,x in zip(m[:4],pt):val=val*pow(x,e,prime)%prime
   q[m[-1]]=(q[m[-1]]+val)%prime
  xy.append(q)
 return xy

def jac(xy):
 d=12; I0=ii[0]; half=pow(2,-1,prime); inv2i=pow(2*I0%prime,-1,prime)
 x=[a for a,b in xy];y=[b for a,b in xy];N=sum(a*a+b*b for a,b in xy)%prime
 z=[(a+I0*b)%prime for a,b in xy];w=[(a-I0*b)%prime for a,b in xy]
 assert N
 A=[]
 for p in range(d):
  for k in range(d):
   s=int(p==0)+int(k==0); cr=[0]*d;ci=[0]*d; val=0
   for j in range(d):
    inds=[j,(j+p)%d,(j+k)%d,(j+p+k)%d]; fac=[z[inds[0]],w[inds[1]],w[inds[2]],z[inds[3]]]
    val+=fac[0]*fac[1]*fac[2]*fac[3]
    for l,ix in enumerate(inds):
     prod=1
     for m,f in enumerate(fac):
      if m!=l:prod*=f
     cr[ix]+=prod;ci[ix]+=prod*I0*(1 if l in (0,3) else -1)
   assert (13*val-s*N*N)%prime==0
   # Conjugate derivatives are obtained by evaluating at swapped z,w and -i.
   dr=[0]*d;di=[0]*d
   for j in range(d):
    inds=[j,(j+p)%d,(j+k)%d,(j+p+k)%d];fac=[w[inds[0]],z[inds[1]],z[inds[2]],w[inds[3]]]
    for l,ix in enumerate(inds):
     prod=1
     for m,f in enumerate(fac):
      if m!=l:prod*=f
     dr[ix]+=prod;di[ix]-=prod*I0*(1 if l in (0,3) else -1)
   C=cr+ci;D=dr+di;dn=[2*x for x in x+y]
   A.append([(13*(c+e)*half-2*s*N*n)%prime for c,e,n in zip(C,D,dn)])
   A.append([13*(c-e)*inv2i%prime for c,e in zip(C,D)])
 return rank(A)
pts=[]
for B in bb:
 for A in aa:
  for T in roots(B-1):
   for U in roots(B+3):
    pt=(T,U,A,B);r=jac(coords(pt));pts.append({'point':pt,'rank':r})
assert len(pts)==16 and all(p['rank']==22 for p in pts),pts
out={'source':'Grassl, ENDM 20 (2005) 151-164, Table 2, p.158','d':12,'norm_polynomial':str(N),'quartic_identities':144,'exact':'PASS','split_prime':prime,'modular_jacobian_shape':[288,24],'rank_points':pts,'rank_characteristic_zero':22}
(Path(__file__).resolve().parents[1]/'certificates/r20_d12_exact.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS: 144/144 exact quartic identities; norm',N)
print('PASS: 16/16 rank 22 over F_'+str(prime))
