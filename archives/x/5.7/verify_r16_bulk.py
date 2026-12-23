#!/usr/bin/env python3
"""Exact cubic-band moments and local atomic-centre spectral bound. No hard-gap claim."""
from fractions import Fraction as F
from pathlib import Path
import math,json,sympy as s
O=Path('results'); M=32
mom=[sum(F(math.factorial(2*k),math.factorial(a)**2*math.factorial(b)**2*math.factorial(k-a-b)**2) for a in range(k+1) for b in range(k-a+1)) for k in range(M+1)]
assert mom[:4]==[1,6,90,1860]
y=[sum(F((-1)**j*math.comb(k,j))*mom[j]/36**j for j in range(k+1)) for k in range(M+1)]
assert all(0<=v<=1 for v in y)
c=F(1,2); B=F(6); band=[]
for k in range(1,M+1):
    B-=6*c*y[k]; band.append(B); c*=F(2*k-1,2*(k+1))
assert B<F('2.12') and B*B<6
# Four-mode CAR: cross term for addition/removal residual pairs.
I=s.eye(16); ops=[]
for k in range(4):
    A=s.zeros(16)
    for j in range(16):
        if j>>k&1:A[j^(1<<k),j]=(-1)**((j&((1<<k)-1)).bit_count())
    ops.append(A)
a,b,A,Bb=ops; Z=2*b.T*b-I; Q=(a.T*a+b.T*b-I)**2
C1,C2=a.T,a; D1,D2=a.T*Z,-Z*a
L1,L2=D1-C1,D2-C2; R1,R2=-A.T,A
assert L1.T*L1+L2.T*L2==4*Q
assert R1.T*R1+R2.T*R2==I
X=L1.T*R1+L2.T*R2
assert (X+X.T)/2==-(a.T*A+A.T*a)
# Direct second-moment centered relation: [H,C] for U/2=1, hop=1.
H=Q-(a.T*A+A.T*a+b.T*Bb+Bb.T*b)
assert H*C1-C1*H-C1==L1+R1
assert H*C2-C2*H-C2==L2+R2
# Rational sqrt enclosures.
def sqrtlo(x,scale=10**12):return F(math.isqrt(x.numerator*scale**2//x.denominator),scale)
def sqrthi(x):return sqrtlo(x)+F(1,10**12)
g=F('.01'); bp=F('1.00005')+g; assert F('1.00005')**2>=1+g*g
khi=F('2.44949'); assert khi*khi>=6
rows=[]
for U in [12,16,24,48,64,128]:
    a0=F(U,2);u=F(U)-2*g*g; d=(sqrtlo(F(U*U+16))-U)/4
    x=min(F(1),2*(band[-1]-d)/u)
    variance=(4*a0*a0-a0*u)*x+6-2*a0*d; assert variance>=0
    sigma=sqrthi(variance)+g*bp
    for delta in map(F,['0','.5','1','2']):
        old=min(F(1),((a0*(3*khi+g*bp)+delta*(khi+g*bp))/(a0*a0-delta*delta))**2,((delta+3*khi+g*bp)/a0)**2)
        new=min(F(1),(sigma/(a0-delta))**2)
        rows.append(dict(U=U,delta=float(delta),defect_upper=float(x),doping_threshold=float(x),old=float(old),new_atomic_center=float(new),combined=float(min(old,new)),exact_combined=str(min(old,new)),variance_upper=float(variance)))
assert next(r for r in rows if r['U']==12 and r['delta']==.5)['combined']<1
out=dict(scope='even periodic cubic sides >64; full untruncated one-mode HH; averaged local addition+removal weights; not a strict gap',degree_in_eps=2*M,band_upper=float(band[-1]),exact_band_upper=str(band[-1]),moments=[str(x) for x in mom],band_sequence=[float(x) for x in band],CAR='exact PASS',rows=rows)
(O/'r16_bulk.json').write_text(json.dumps(out,indent=2)+'\n');print('band bound',out['band_upper']);print('\n'.join(str(r) for r in rows if r['delta'] in [.5,1]))
