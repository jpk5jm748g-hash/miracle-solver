#!/usr/bin/env python3
"""Exact cyclic WH 8b fiducial, Appleby et al. (2014), eqs. 19,99.
The tensor basis is converted back to the standard cyclic shift/clock basis.
"""
import sympy as s
from sympy.polys.rings import ring
from sympy import ZZ
from pathlib import Path
import json, math
R,q,t=ring('q,t',ZZ)
f=q**8+1; h=t**4-4*t*t-1
red=lambda a:R(a).rem([f,h])
def conj(a):
 return red(sum(c*q**((-i)%16)*t**j for (i,j),c in a.terms()))
def sumR(seq):return sum(seq,R.zero)
s2=q**2+q**14
assert red(s2*s2-2)==0
records=[]
for phase in range(4):
 B=q**(4*phase)*t
 w=[R.zero,R.zero,q**11*(1+B),q**11+B*q**3,s2*q**5,B*s2*q**13,-1+B*q**4,1+B*q**4]
 u=[R.zero]*8
 for r in range(2):
  for s0 in range(2):
   for j in range(2):
    a=s0+2*j; k=4*r+2*s0+j
    u[a]+=w[k];u[a+4]+=(-1)**r*w[k]
 u=list(map(red,u));ub=[conj(a) for a in u]
 N=red(sumR(a*b for a,b in zip(u,ub)))
 assert N==12*(1+t*t),N
 for a in range(8):
  for b in range(8):
   C=red(sumR(u[j]*ub[(j+a)%8]*ub[(j+b)%8]*u[(j+a+b)%8] for j in range(8)))
   assert red(9*C-(int(a==0)+int(b==0))*N*N)==0,(phase,a,b)
   O=red(sumR(ub[(j+a)%8]*u[j]*q**(2*b*j) for j in range(8)))
   assert red((1 if a==b==0 else 9)*O*conj(O)-N*N)==0,(phase,a,b)
 records.append({'phase':phase,'quartic_identities':64,'overlap_identities':64,'norm_polynomial':str(N)})
print('PASS: four exact cyclic WH 8b fiducials; 256 quartic and 256 direct overlap identities')
# Exact rank check for phase zero. Real/imaginary derivatives use i=q^4.
# Compute v again for phase=0, then reduce all q,t roots in a split finite field.
B=t; w=[R.zero,R.zero,q**11*(1+B),q**11+B*q**3,s2*q**5,B*s2*q**13,-1+B*q**4,1+B*q**4]
u=[R.zero]*8
for r in range(2):
 for s0 in range(2):
  for j in range(2):
   a=s0+2*j;k=4*r+2*s0+j;u[a]+=w[k];u[a+4]+=(-1)**r*w[k]
u=list(map(red,u));ub=[conj(a) for a in u]
for p in s.primerange(17,20000):
 if (p-1)%16:continue
 ts=[a for a in range(p) if (a**4-4*a*a-1)%p==0]
 if len(ts)==4:break
else:raise RuntimeError('no split prime')
qs=[a for a in range(p) if pow(a,8,p)==p-1];assert len(qs)==8

def ev(poly,a,b):return sum(c*pow(a,i,p)*pow(b,j,p) for (i,j),c in poly.terms())%p
def rank(A):
 A=[[x%p for x in row] for row in A]; r=0
 for j in range(len(A[0])):
  k=next((k for k in range(r,len(A)) if A[k][j]),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r];m=pow(A[r][j],-1,p);A[r]=[x*m%p for x in A[r]]
  for k in range(r+1,len(A)):
   m=A[k][j];A[k]=[(x-m*y)%p for x,y in zip(A[k],A[r])]
  r+=1
 return r
rr=[]
for a in qs:
 for b in ts:
  I=pow(a,4,p);inv2=pow(2,-1,p);inv2i=pow(2*I,-1,p)
  v=[ev(x,a,b) for x in u];vb=[ev(x,a,b) for x in ub]
  N=sum(x*y for x,y in zip(v,vb))%p;assert N
  A=[]
  for k in range(8):
   for l in range(8):
    dr=[0]*8;di=[0]*8;drb=[0]*8;dib=[0]*8;h0=int(k==0)+int(l==0)
    for j in range(8):
     ix=[j,(j+k)%8,(j+l)%8,(j+k+l)%8];fac=[v[ix[0]],vb[ix[1]],vb[ix[2]],v[ix[3]]];facb=[vb[ix[0]],v[ix[1]],v[ix[2]],vb[ix[3]]]
     for m,idx in enumerate(ix):
      sign=1 if m in (0,3) else -1
      aa=9*math.prod(fac[n] for n in range(4) if n!=m);bb=9*math.prod(facb[n] for n in range(4) if n!=m)
      dr[idx]+=aa;di[idx]+=I*sign*aa;drb[idx]+=bb;dib[idx]-=I*sign*bb
    for j in range(8):
     dx=2*h0*N*(v[j]+vb[j]);dy=2*h0*N*I*(vb[j]-v[j]);dr[j]-=dx;drb[j]-=dx;di[j]-=dy;dib[j]-=dy
    A.append([(x+y)*inv2%p for x,y in zip(dr,drb)]+[(x+y)*inv2%p for x,y in zip(di,dib)])
    A.append([(x-y)*inv2i%p for x,y in zip(dr,drb)]+[(x-y)*inv2i%p for x,y in zip(di,dib)])
  rk=rank(A);assert rk==14,(p,a,b,rk);rr.append({'q':a,'t':b,'rank':rk,'norm':N})
print(f'PASS: F_{p} all {len(rr)} split reductions rank 14')
Path('certificates/r22_d8_exact.json').write_text(json.dumps({'source':'Appleby et al., QIC 14 (2014) 339-360, eqs 19,99','quotient':['q^8+1','t^4-4*t^2-1'],'fiducials':records,'rank_prime':int(p),'rank_records':rr},indent=2)+'\n')
# Nonreal embedding t=i sqrt(sqrt(5)-2): algebraic 'flat' involution
# fixes t, but the ordinary conjugation sends t to -t.
A=[R.from_dict({(i,0):c for (i,j),c in x.terms() if j==0}) for x in u]
B=[R.from_dict({(i,j-1):c for (i,j),c in x.terms() if j>0}) for x in u]
assert all(red(A[j]+t*B[j]-u[j])==0 for j in range(8))
assert red(sumR(x*conj(x) for x in A))==12
assert red(sumR(x*conj(x) for x in B))==12
assert red(sumR(conj(x)*y for x,y in zip(A,B)))==0
# delta=-4*t^2/(1+t^2)^2 at the imaginary embedding, positive there.
num=-4*t*t; den=(1+t*t)**2
assert red(num*num-num*den-den*den)==0
# Exact variance of the top eigenspace of the ghost Hermitian part (A).
NN=12; total=R.zero
for a in range(8):
 for b in range(8):
  if a==b==0:continue
  O=red(sumR(conj(A[(j+a)%8])*A[j]*q**(2*b*j) for j in range(8)))
  total+=red((9*O*conj(O)-NN*NN)**2)
res=red(total);assert all(key==(0,0) for key,c in res.terms())
from fractions import Fraction
variance=Fraction(int(res.get((0,0),0)),81*NN**4)
print('PASS: conjugate ghost norm excess golden ratio; exact rounded variance',variance)
path=Path('certificates/r22_d8_exact.json');data=json.loads(path.read_text());data['imaginary_embedding']={'t_squared':'2-sqrt(5)','delta':'(1+sqrt(5))/2','rounded_variance':str(variance)};path.write_text(json.dumps(data,indent=2)+'\n')
