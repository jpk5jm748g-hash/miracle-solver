#!/usr/bin/env python3
"""Exact local CAR identities; untruncated spectral theorem is analytic.
The finite matrices represent four canonical fermion modes, not a phonon cutoff.
"""
from pathlib import Path
import json,math
from fractions import Fraction as F
import sympy as s
N=16; a=[]
for k in range(4):
    m=s.zeros(N)
    for j in range(N):
        if j>>k&1:m[j^(1<<k),j]=(-1)**((j&((1<<k)-1)).bit_count())
    a.append(m)
c,b,A,B=a; I=s.eye(N); Z=2*b.T*b-I; T=-(c.T*A+A.T*c+b.T*B+B.T*b); C=c.T; D=C*Z
comm=lambda x,y:x*y-y*x
anti=lambda x,y:x*y+y*x
assert anti(C,C.T)==I and anti(D,D.T)==I
R=comm(T,D); R0=comm(T,C)
assert R==-A.T*Z+2*C*(b.T*B-B.T*b) and R0==-A.T
M=anti(R,R.T); assert (M-I)*(M-5*I)*(M-9*I)==s.zeros(N)
assert M.eigenvals()=={s.Integer(1):10,s.Integer(5):4,s.Integer(9):2}
assert anti(R0,R0.T)==I
# Local centered Hubbard interaction is U/2 times Q; check normalized U/2=1.
Q=(c.T*c+b.T*b-I)**2
assert comm(Q,C)==D and comm(Q,D)==C
# Rational upper enclosures: sqrt(z)<=2.44949, sqrt(1+(.01)^2)<=1.00005.
k=F('2.44949');g=F('.01');ph=F('1.00005')+g
assert k*k>=6 and F('1.00005')**2>=1+g*g
rC=k+g*ph; rD=3*k+g*ph
rows=[]
for U in [12,16,24,48,64,128]:
    for de in [0,1,2]:
        a=F(U,2);d=F(de);assert a>d
        # W_C<=min(1,((a*rD+d*rC)/(a*a-d*d))^2, ((d+rD)/a)^2)
        bound=min(F(1),((a*rD+d*rC)/(a*a-d*d))**2,((d+rD)/a)**2)
        rows.append(dict(U=U,half_window=de,weight_upper=float(bound),exact_upper=str(bound)))
# Passive and nonpassive open-box inverse-moment inequality: exact finite algebraic test.
# H diagonal, X Hermitian, arbitrary normalized stationary populations, J=i[H,X].
ener=[F(0),F(1,5),F(3),F(4)];X=[[F((i+j+1)%5,7) for j in range(4)] for i in range(4)]
inv=[]
for p in [[F(4,10),F(3,10),F(2,10),F(1,10)],[F(1,10),F(3,10),F(2,10),F(4,10)]]:
    mean=sum(p[i]*X[i][i] for i in range(4));var=sum(p[i]*sum(X[i][j]**2 for j in range(4)) for i in range(4))-mean**2
    atoms=[(ener[j]-ener[i],2*(p[i]-p[j])*(ener[j]-ener[i])*X[i][j]**2) for i in range(4) for j in range(i+1,4)]
    invm=sum(abs(m)/nu for nu,m in atoms);assert invm<=2*var
    for delta in [F(1,4),F(2),F(4)]:assert sum(abs(m) for nu,m in atoms if nu<=delta)<=2*delta*var
    inv.append(dict(population=[str(x) for x in p],inverse_moment=str(invm),twice_variance=str(2*var)))
out=dict(CAR='PASS exact',residual_anticommutator_eigenvalues={'1':10,'5':4,'9':2},rows=rows,inverse_moment_tests=inv,scope='uniform upper bound on integrated local central spectral weight; not a hard charge gap; inverse-moment localization criterion not verified for bulk pump')
Path('results/r15_spectral.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
