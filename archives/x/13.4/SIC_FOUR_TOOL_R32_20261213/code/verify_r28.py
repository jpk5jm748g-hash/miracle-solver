#!/usr/bin/env python3
"""Integer NTT/CRT and exact algebraic residual tests. No external solver."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd,lcm
import csv,hashlib,json,platform
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
class Alg:
 def __init__(self,f,p=0): self.f=f;self.r=len(f)-1;self.p=p;self.zero=(0,)*(2*self.r)
 def red(self,a):
  a=list(a)+[0]*max(0,self.r-len(a));r=self.r
  for k in range(len(a)-1,r-1,-1):
   for j in range(r):a[k-r+j]-=a[k]*self.f[j]
  return tuple(x%self.p if self.p else x for x in a[:r])
 def prod(self,a,b):
  c=[0]*(2*self.r-1)
  for j,x in enumerate(a):
   for k,y in enumerate(b):c[j+k]+=x*y
  return self.red(c)
 def scale(self,a,s):return tuple(x*s%self.p if self.p else x*s for x in a)
 def add(self,a,b):return tuple((x+y)%self.p if self.p else x+y for x,y in zip(a,b))
 def sub(self,a,b):return self.add(a,self.scale(b,-1))
 def mul(self,a,b):
  r=self.r;ar,ai=a[:r],a[r:];br,bi=b[:r],b[r:]
  return self.sub(self.prod(ar,br),self.prod(ai,bi))+self.add(self.prod(ar,bi),self.prod(ai,br))
 def conj(self,a):return a[:self.r]+self.scale(a[self.r:],-1)
 def total(self,a):
  s=self.zero
  for v in a:s=self.add(s,v)
  return s

def ntt(a,w,p,inv=False):
 a=list(a);n=len(a);j=0
 if inv:w=pow(w,-1,p)
 for i in range(1,n):
  k=n>>1
  while j&k:j^=k;k>>=1
  j^=k
  if i<j:a[i],a[j]=a[j],a[i]
 k=2
 while k<=n:
  v=pow(w,n//k,p)
  for i in range(0,n,k):
   x=1
   for j in range(i,i+k//2):
    u,t=a[j],a[j+k//2]*x%p;a[j]=(u+t)%p;a[j+k//2]=(u-t)%p;x=x*v%p
  k*=2
 return [x*pow(n,-1,p)%p for x in a] if inv else a

def root(p,L):
 for g in range(2,p):
  w=pow(g,(p-1)//L,p)
  if pow(w,L//2,p)!=1:
   assert pow(w,L,p)==1;return w
 raise AssertionError

def cycle(A,a,b,L,w):
 d=len(a);r=2*A.r;p=A.p
 aa=[ntt([v[j]%p for v in a]+[0]*(L-d),w,p) for j in range(r)]
 bb=[ntt([v[j]%p for v in b]+[0]*(L-d),w,p) for j in range(r)]
 cc=[A.mul(x,y) for x,y in zip(zip(*aa),zip(*bb))]
 v=list(zip(*[ntt([x[j] for x in cc],w,p,True) for j in range(r)]))
 return [A.add(v[k],v[k+d]) if k+d<2*d-1 else v[k] for k in range(d)]

def residual(f,z,p=0,L=0):
 A=Alg(f,p);d=len(z);N=A.total(A.mul(x,A.conj(x)) for x in z);N2=A.mul(N,N);out=[]
 if p:w=root(p,L)
 for u in range(d):
  a=[A.mul(z[j],A.conj(z[(j+u)%d])) for j in range(d)]
  if p:c=cycle(A,a,[A.conj(a[-j%d]) for j in range(d)],L,w)
  for k in range(d):
   v=c[-k%d] if p else A.total(A.mul(a[j],A.conj(a[(j+k)%d])) for j in range(d))
   out.extend(A.sub(A.scale(v,d+1),A.scale(N2,int(u==0)+int(k==0))))
 return out,N

def certify(f,z):
 A=Alg(f);r=A.r;d=len(z);x=sp.Symbol('x');poly=sp.Poly.from_list(f[::-1],x,domain=sp.ZZ)
 assert f[-1]==1 and poly.is_irreducible and poly.count_roots(-sp.oo,sp.oo)>0 and any(any(a) for a in z)
 M=max(sum(map(abs,A.red([0]*k+[1]))) for k in range(2*r-1));B=max(sum(map(abs,a)) for a in z)
 H=(3*d*d+d)*M**3*B**4;L=1<<(2*d-2).bit_length();P=1;ps=[];rr=[0]*(2*r*d*d);c=(10**9//L)*L+1
 while P<=2*H:
  while not sp.isprime(c):c+=L
  p=c;c+=L;ps.append(p);a,_=residual(f,z,p,L);inv=pow(P,-1,p)
  rr=[v+P*((w-v)*inv%p) for v,w in zip(rr,a)];P*=p
 rr=[v-P if 2*v>P else v for v in rr];assert max(map(abs,rr))<=H
 check,N=residual(f,z);assert rr==check
 return rr,N,dict(dimension=d,degree=r,NTT_length=L,bound_H=str(H),CRT_product=str(P),primes=ps,quartic_rows=d*d,zero_residual=not any(rr),independent_direct_replay=True)

def sectors():
 checks=0;triples=0
 for d in range(2,49):
  m=d if d%2 else 2*d;g=gcd(2,d)
  for p in range(d):
   for q in range(d):
    e=[(p*q+2*q*j)%m for j in range(d) if (p+2*j)%d==0]
    if g==1:assert e==[0]
    elif p%2:assert not e
    elif q%2:assert len(e)==2 and (e[1]-e[0])%m==d
    else:assert e==[0,0]
    checks+=1
 for d in range(2,129):
  for a in range(d+1):
   for b in range(d-a+1):
    c=d-a-b;x=a-c;y=b-c
    if x*x-x*y+y*y!=gcd(3,d):continue
    k=d//3;target=([k-1,k,k+1],[k,k,k+1],[k,k+1,k+1])[d%3]
    assert sorted([a,b,c])==target;triples+=1
 x=sp.Symbol('x');f=sp.Poly(x*x+x+1,x);red=lambda a:sp.Poly(a,x).rem(f).as_expr();v=[1,x,x];a=1+2*x
 H=sp.Matrix(3,3,lambda j,k:x**((2*j*j+j*k)%3));assert all(red(y)==0 for y in H*sp.Matrix(v)-a*sp.Matrix(v))
 assert any(red((H-a*sp.eye(3)).extract(I,J).det())!=0 for I in [(0,1),(0,2),(1,2)] for J in [(0,1),(0,2),(1,2)])
 assert all(red(x**((2*(j-1))%3)*v[(j-1)%3]-x*x*v[j])==0 for j in range(3))
 return dict(parity_trace_checks=checks,multiplicity_triples=triples,d3_excluded_i_eigenline=True)

def main():
 rec={'environment':{'python':platform.python_version(),'sympy':sp.__version__},'sectors':sectors()};print('PASS sectors',rec['sectors'],flush=True)
 rows=[([-3,0,1],[(2,0,0,0),(-1,1,1,-1)]),([0,1],[(0,0),(1,0),(-1,0)]),([1,2,1,2,1],[(1,0,0,0,0,0,0,0)]+[(-2,-1,-2,-1,0,0,0,0) if j in (1,2,4) else (0,1,0,0,0,0,0,0) for j in range(1,7)])]
 rec['known_exact']=[]
 for f,z in rows:
  rr,N,c=certify(f,z);assert not any(rr);rec['known_exact'].append(c);print('PASS known exact d',len(z),flush=True)
 rr,N,c=certify([-3,0,1],[(10**14,0,0,0),(3,2,5,7),(4,-2,1,9),(11,1,0,0)]);assert any(rr) and len(c['primes'])>1;rec['negative_test']=c
 path=ROOT/'data'/'r28_d64_c0.csv';b=path.read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='91957ace2882d178f49fe842a36bba3e11592659'
 with path.open() as h:rows=list(csv.DictReader(h))
 assert [int(x['index']) for x in rows]==list(range(64));z=[(F(x['real']),F(x['imag'])) for x in rows];Q=lcm(*(v.denominator for a in z for v in a));z=[(int(u*Q),int(v*Q)) for u,v in z]
 rr,N,c=certify([0,1],z);assert N[1]==0 and N[0]>0;d=len(z);V=F(d*sum(x*x for x in rr),(d+1)**2*N[0]**4);assert 0<V<F(1,10**29)
 c.update(source='Hayata-Yamasaki-Group/sic-povm v1.0.0 data/d64/m1/c0.csv',blob_sha1='91957ace2882d178f49fe842a36bba3e11592659',common_denominator=str(Q),norm_integer=str(N[0]),variance_numerator=str(V.numerator),variance_denominator=str(V.denominator),variance_display=format(float(V),'.16e'))
 rec['d64_rational_near_sic']=c;print('PASS d64 exact rational residual',c['variance_display'],len(c['primes']),'primes',flush=True)
 rec['scope']='Finite exact algebraic/rational tests; not an exact d64 algebraic witness or new Lean run.'
 (ROOT/'certificates'/'r28_exact.json').write_text(json.dumps(rec,indent=2)+'\n')
if __name__=='__main__':main()
