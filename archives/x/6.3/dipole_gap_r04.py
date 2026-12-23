#!/usr/bin/env python3
"""Exact Coulomb repulsion compression on 1s2p and 1s3p triplet P channels."""
import sympy as s
import json
from pathlib import Path
from math import factorial
x,y=s.symbols('x y',nonnegative=True)
R,r,d=s.symbols('R r d',nonnegative=True)
a=[s.Rational(1),s.Rational(2,3)];pol=[s.Integer(1),1-r/3]

def integral(p,A,B):
    tot=0
    for swap in [False,True]:
        f=s.Poly(p.subs({R:x if swap else x+y,r:x+y if swap else x,d:y},simultaneous=True),x,y)
        C=B if swap else A
        tot+=sum(v*factorial(i)*factorial(j)/(A+B)**(i+1)/C**(j+1) for (i,j),v in f.terms())
    return tot
S=s.diag(*[s.Rational(1,16)*sum(v*factorial(i+4)/(2*a[j])**(i+5) for (i,),v in s.Poly(pol[j]**2,r).terms()) for j in range(2)])
U=s.zeros(2);U0=s.zeros(2)
for i in range(2):
    for j in range(2):
        direct=R*r**3*((R+r)**3-d**3)*pol[i]*pol[j]/3
        exch=R*r*((R**2+r**2)*((R+r)**3-d**3)/3-((R+r)**5-d**5)/5)*pol[j].subs(r,R)*pol[i]/2
        U[i,j]=integral(direct,s.Integer(4),a[i]+a[j])-integral(exch,2+a[j],2+a[i])
        U0[i,j]=2*integral(R**2*r**4*pol[i]*pol[j]*(R+r),s.Integer(4),a[i]+a[j])
assert U==U.T and U.det()>0 and U[0,0]>0
print('S',S,'U',U,'mean u',float(U[0,0]/S[0,0]),float(U[1,1]/S[1,1]),flush=True)
H=s.diag(-s.Rational(5,2)*S[0,0],-s.Rational(20,9)*S[1,1])+S*U.inv()*S
print('compressed H', H)
for z in [-s.Rational(17,8),-s.Rational(43,20),-s.Rational(217,100),-s.Rational(87,40),-s.Rational(218,100)]:
    A=H-z*S
    print('bound candidate',z,'PSD?',A[0,0]>=0 and A[1,1]>=0 and A.det()>=0,'det',float(A.det()),'diagonal',float(A[0,0]),float(A[1,1]))
A=H+s.Rational(43,20)*S
assert A[0,0]>0 and A[1,1]>0 and A.det()>0
print('rank-two triplet P lower bound -43/20: EXACT PASS')
print('eigenvalues (display only)', (S.inv()*H).evalf().eigenvals())
Path('dipole_gap_r04.json').write_text(json.dumps({'S':[[str(S[i,j]) for j in range(2)] for i in range(2)],'U':[[str(U[i,j]) for j in range(2)] for i in range(2)],'compressed_H':[[str(H[i,j]) for j in range(2)] for i in range(2)]},indent=2)+'\n')
