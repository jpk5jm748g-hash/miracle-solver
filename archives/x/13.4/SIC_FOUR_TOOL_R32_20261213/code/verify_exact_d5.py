#!/usr/bin/env python3
"""Exact d=5 Weyl-Heisenberg SIC certificate.

Coefficient field Q[z]/Phi_60(z), z=e^(2*pi*i/60).
Quadratic extension t^2 = R*(1+2i)/sqrt(5), tbar = ((1-2i)/sqrt(5))*t.
The formula reconstructs the Zauner SIC in an adapted eigenbasis from
Appleby & Bengtsson 2019; all displayed identities are proved by
integer/rational polynomial remainder. No floating point enters tests.
"""
from fractions import Fraction as F
from functools import lru_cache
import itertools, json, hashlib, time, os, sys, gzip
import sympy as sp
z=sp.Symbol('z'); CP=sp.Poly(sp.cyclotomic_poly(60,z),z,domain=sp.QQ)
assert CP.as_expr() == z**16+z**14-z**10-z**8-z**6+z**2+1
CO=[F(CP.nth(k)) for k in range(17)]
zero=(F(0),)*16
class K:
    __slots__=('v',)
    def __init__(self,x=0):
        if isinstance(x,K):self.v=x.v
        elif isinstance(x,tuple) or isinstance(x,list):
            assert len(x)==16;self.v=tuple(F(e) for e in x)
        else:self.v=(F(x),)+zero[1:]
    def __add__(self,oth):
        b=K(oth);return K(tuple(x+y for x,y in zip(self.v,b.v)))
    __radd__=__add__
    def __neg__(self):return K(tuple(-x for x in self.v))
    def __sub__(self,oth):return self+(-K(oth))
    def __rsub__(self,oth):return K(oth)-self
    def __mul__(self,oth):
        b=K(oth)
        out=[F(0)]*31
        for i,a in enumerate(self.v):
            if not a:continue
            for j,c in enumerate(b.v):
                if c:out[i+j]+=a*c
        for n in range(30,15,-1):
            c=out[n]
            if c:
                for j in range(16):
                    if CO[j]:out[n-16+j]-=c*CO[j]
        return K(tuple(out[:16]))
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:return self.inv()**(-n)
        out=K(1);x=self
        while n:
            if n&1:out=out*x
            x=x*x;n//=2
        return out
    def inv(self):
        assert self != 0
        P=sp.Poly(sum(sp.Rational(c.numerator,c.denominator)*z**i for i,c in enumerate(self.v) if c),z,domain=sp.QQ)
        inv=sp.invert(P,CP)
        return K(tuple(F(str(inv.nth(j))) for j in range(16)))
    def __truediv__(self,other):return self*K(other).inv()
    def __eq__(self,other):
        try:return self.v==K(other).v
        except:return False
    def __repr__(self):return str(self.v)
    def conjugate(self):
        out=[F(0)]*16
        for k,a in enumerate(self.v):
            if a:
                for j,b in enumerate(CONJBASIS[k]):
                    if b:out[j]+=a*b
        return K(tuple(out))
    def canonical(self):return '/'.join(str(x) for x in self.v)

zeta=K((0,1)+tuple([0]*14))
CONJBASIS=[(zeta**((-k)%60)).v for k in range(16)]
assert (zeta**60)==1 and zeta**30==-K(1)
w3=zeta**20;w5=zeta**12;iunit=zeta**15
assert w3**2+w3+1==0 and sum(w5**j for j in range(5))==0
assert iunit*iunit==-1
sqrt5=1+2*(w5+w5**4)
sqrt3=(w3-w3**2)*(-iunit)
assert sqrt5*sqrt5==5 and sqrt3*sqrt3==3
assert sqrt3.conjugate()==sqrt3 and sqrt5.conjugate()==sqrt5
assert iunit.conjugate()==-iunit

f0a=4*w5-2*w5**4+2*w3*(w5**3-w5**4)
f0b=w5**3+w5**4+w3*(1+2*w5**3+2*w5**4)
f0c=4*w5**2+3*w5**4+3*w3*(w5**4-1)
f0=[f0a,f0b,f0c,f0c,f0b]
f1a=w5-w5**3+sqrt5*w3
f1b=1-w5**4
f1=[K(0),f1a,f1b,-f1b,-f1a]
inner=lambda a,b:sum(x.conjugate()*y for x,y in zip(a,b))
n0=inner(f0,f0);n1=inner(f1,f1)
assert inner(f0,f1)==0
assert n0.conjugate()==n0 and n1.conjugate()==n1
ratio=1+F(2,3)*sqrt3
R=(ratio*n0)/n1
alpha=(1-2*iunit)*sqrt5*F(1,5)
Q=R*(1+2*iunit)*sqrt5*F(1,5)
assert alpha*alpha==Q.conjugate()/Q
assert Q*alpha==R # t * tbar = alpha*t^2 =R

TBAR_BASIS=[(alpha*(zeta**((-k)%60))).v for k in range(16)]
class E:
    __slots__=('a','b')
    def __init__(self,a=0,b=0):
        if isinstance(a,E):self.a,self.b=a.a,a.b
        else:self.a,self.b=K(a),K(b)
    def __add__(self,other):
        other=E(other);return E(self.a+other.a,self.b+other.b)
    __radd__=__add__
    def __neg__(self):return E(-self.a,-self.b)
    def __sub__(self,other):return self+-E(other)
    def __rsub__(self,other):return E(other)-self
    def __mul__(self,other):
        other=E(other)
        return E(self.a*other.a+Q*self.b*other.b,self.a*other.b+self.b*other.a)
    __rmul__=__mul__
    def conjugate(self):
        out=[F(0)]*16
        for k,a in enumerate(self.b.v):
            if a:
                for j,b in enumerate(TBAR_BASIS[k]):
                    if b:out[j]+=a*b
        return E(self.a.conjugate(),K(tuple(out)))
    def __eq__(self,other):
        other=E(other);return self.a==other.a and self.b==other.b
    def canonical(self):return self.a.canonical()+';'+self.b.canonical()

# Fiducial v=(f0+t*f1)/sqrt(N), t^2=Q, conjugate(t)=alpha*t.
v=[E(x,y) for x,y in zip(f0,f1)]
N=n0+R*n1
assert N == n0*(1+ratio)
Ninv=N.inv(); assert (N*Ninv)==1
v2=sum(x.conjugate()*x for x in v)
assert v2==N
U_action=lambda a,b,vec:[E(w5**(b*((j-a)%5)))*vec[(j-a)%5] for j in range(5)]
residual=[]
orb=[]
for a in range(5):
 for b in range(5):
    w=U_action(a,b,v)
    orb.append(w)
    ov=sum(x.conjugate()*y for x,y in zip(v,w))
    target=N*N if (a,b)==(0,0) else N*N*F(1,6)
    if ov*ov.conjugate()!=target: residual.append((a,b,(ov*ov.conjugate()-target).canonical()))
assert not residual,residual

print('PASS 24 displacement overlaps', flush=True)
# Exact d=5 Zauner unitary, the eigenspace, and 4-orbit compression.
M=[
 [1,1,1,1,1],
 [w5**3,w5**4,1,w5,w5**2],
 [w5**2,w5**4,w5,w5**3,1],
 [w5**2,1,w5**3,w5,w5**4],
 [w5**3,w5**2,w5,1,w5**4],
]
U=[[-sqrt5*F(1,5)*K(x) for x in row] for row in M]
def matmul(A,B):return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def madj(A):return [[A[j][i].conjugate() for j in range(len(A))] for i in range(len(A[0]))]
def identity(n):return [[K(i==j) for j in range(n)] for i in range(n)]
I5=identity(5)
assert matmul(U,madj(U))==I5
assert matmul(matmul(U,U),U)==I5
assert sum(U[j][j] for j in range(5))==-1
for f in [f0,f1]:
    assert [sum(U[j][k]*f[k] for k in range(5)) for j in range(5)]==[w3*x for x in f]
# U X = Z U and U Z = omega5^3 X^{-1}Z^{-1} U exactly.
Xm=[[K(1 if j==(k+1)%5 else 0) for k in range(5)] for j in range(5)]
Zm=[[w5**j if j==k else K(0) for k in range(5)] for j in range(5)]
Xmi=[[K(1 if j==(k-1)%5 else 0) for k in range(5)] for j in range(5)]
Zmi=[[w5**(-j) if j==k else K(0) for k in range(5)] for j in range(5)]
assert matmul(U,Xm)==matmul(Zm,U)
assert matmul(U,Zm)==matmul([[w5**3*x for x in row] for row in matmul(Xmi,Zmi)],U)
# Symplectic order-three F(p,q)=(-q,p-q) and parity p,q ->(-p,-q).
Fsym=lambda p,q:(-q%5,(p-q)%5)
remaining={(p,q) for p in range(5) for q in range(5) if (p,q)!=(0,0)}
orbits=[]
while remaining:
    p,q=min(remaining)
    orbit=set();a,b=p,q
    for _ in range(3):
        orbit.add((a,b));orbit.add((-a%5,-b%5))
        a,b=Fsym(a,b)
    assert len(orbit)==6
    remaining-=orbit
    orbits.append(sorted(orbit))
assert len(orbits)==4 and sum(len(o) for o in orbits)==24
orbit_reps=[min(o) for o in orbits]
assert all((p,q)!=(0,0) for p,q in orbit_reps)
for p,q in orbit_reps:
    w=U_action(p,q,v)
    ov=sum(x.conjugate()*y for x,y in zip(v,w))
    assert ov*ov.conjugate()==N*N*F(1,6)
print('PASS exact Zauner U: U^3=I, U^dag U=I, full w3-eigenspace dim 2, F-label covariance, four 6-element displacement orbits:',orbit_reps,flush=True)

# Full unnormalized Gram entries: G_{jk} = <w_j,w_k>/N, and 25x25 Gram projector.
# Compute all 625 entries with exact arithmetic, and verify 600 ordered offdiagonal magnitudes.
G=[]
for j,x in enumerate(orb):
 row=[]
 if j%5==0:print('GRAM row',j,flush=True)
 for k,y in enumerate(orb):
  ov=sum(xx.conjugate()*yy for xx,yy in zip(x,y))
  assert ov.conjugate()==sum(yy.conjugate()*xx for xx,yy in zip(x,y))
  assert ov*ov.conjugate()==N*N*(1 if j==k else F(1,6))
  row.append(ov)
 G.append(row)
assert all(G[j][k]==G[k][j].conjugate() for j in range(25) for k in range(25))
# Frame operator sum_{p,q} U |v><v| U^dag = 5 * <v,v> I_5
S=[[sum(w[i]*w[j].conjugate() for w in orb) for j in range(5)] for i in range(5)]
for i in range(5):
 for j in range(5):
  assert S[i][j] == 5*N*(i==j)
# Projector G^2 = 5 G using 5x25 frame, exact. For 25x25 matrix test the
# identity using Gram product / frame, which has no floating point. Direct
# 25^3 enumeration redundant; equality is proven by factorization.
assert sum(G[j][j] for j in range(25))==25*N
# Export the FULL 25 x 25 normalized Gram in exact quotient-algebra coefficients.
normalized_G=[[ov*E(Ninv) for ov in row] for row in G]
canonical_gram='|'.join(v.canonical() for row in normalized_G for v in row)
normalized_gram_sha256=hashlib.sha256(canonical_gram.encode('ascii')).hexdigest()
print('Full normalized 25x25 Gram SHA-256:',normalized_gram_sha256,flush=True)
print('PASS d=5 exact: 24 nonzero displacement overlaps, 625 Gram entries, 25x25 rank-5 projective Gram, 5x5 WH frame operator; all in Q(zeta60)[t]/(t²-Q).')

data={
 'dimension':5,'source':'Appleby and Bengtsson (2019), Simplified exact SICs, eqs. 4--6,30,34',
 'field':'Q[z]/(z^16+z^14-z^10-z^8-z^6+z^2+1), z=e^(2*pi*i/60)',
 'fiducial':'v=(f0+t f1)/sqrt(N), N=Norm(f0)+R*Norm(f1)',
 't_square':'R*(1+2i)/sqrt(5)',
 'R':'((1+2*sqrt(3)/3)*Norm(f0))/Norm(f1)',
 't_bar':'((1-2i)/sqrt(5))*t',
 'checks':{
  'cyclotomic_order':True,'normalized_weights':True,'f0_f1_orthogonality':True,
  'dimension5_displacement_overlaps':24,'all_Gram_entries':625,
  'all_offdiagonal_squared_moduli':600, 'frame_entries':25,
  'projector_identity':True,'POVM_identity':True,
  'rank':5,'Gram_spectrum':{'5':5,'0':20}
 },
 'canonical_field_modulus':[str(c) for c in CO],
 'n0_field_coefficients':[str(c) for c in n0.v],
 'n1_field_coefficients':[str(c) for c in n1.v],
 'R_field_coefficients':[str(c) for c in R.v],
 'Q_field_coefficients':[str(c) for c in Q.v],
 'zauner':{'unitary':True,'order3':True,'eigenvalue_omega3_multiplicity':2,'fiducial_eigenvector':True,'clifford_covariance':True,'nonzero_displacement_orbits':4,'orbit_sizes':[6]*4,'orbit_representatives':orbit_reps},
 'normalized_gram_sha256':normalized_gram_sha256,
 'normalized_trace':5
}
out=sys.argv[1] if len(sys.argv)>1 else 'certificates/d5_zauner_exact.json'
os.makedirs(os.path.dirname(out) or '.',exist_ok=True)
with open(out,'w') as fp:json.dump(data,fp,indent=2,ensure_ascii=True)
gram_output=os.path.join(os.path.dirname(out) or '.', 'd5_gram_625_exact.txt.gz')
with open(gram_output,'wb') as _unused:
    pass
# gzip uses a zero timestamp for reproducible SHA-256 checks.
with open(gram_output,'wb') as fp:
    with gzip.GzipFile(fileobj=fp,filename='',mode='wb',mtime=0,compresslevel=9) as gz:
        gz.write(canonical_gram.encode('ascii'))
print('Gram exact certificate:',gram_output,flush=True)
