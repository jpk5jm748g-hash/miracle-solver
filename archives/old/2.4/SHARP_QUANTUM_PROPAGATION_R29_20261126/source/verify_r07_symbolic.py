#!/usr/bin/env python3
"""Independent exact-arithmetic R07 proof-interface checks via SymPy."""
from pathlib import Path
from math import factorial,comb
import sympy as s
ROOT=Path(__file__).resolve().parent.parent

def ring(n):
    H=s.zeros(n,n)
    for k in range(n-1): H[k,k+1]=H[k+1,k]=1
    H[0,n-1]=H[n-1,0]=-1
    return H

def action(R,H,g):
    n=H.rows
    D=-s.I*(H*R-R*H)
    for i in range(n):
        for j in range(n):
            if i!=j: D[i,j]-=(g[i]+g[j])*R[i,j]/2
    return D

# symbolic four-ring, two arbitrary positive rates on opposite arms
H=ring(4);g1,g3=s.symbols('gamma_1 gamma_3',nonnegative=True)
g=[0,g1,0,g3];K=H-s.I*s.diag(*g)/2
assert s.simplify((K**2)[2,0])==0
assert s.simplify((K**3)[2,0]+s.I*(g1-g3)/2)==0
R=s.zeros(4,4);R[0,0]=1
for n in range(5):
    assert s.simplify(R[2,2])==0,(n,R[2,2]);R=action(R,H,g)
assert s.simplify(R[2,2]/factorial(5)-(g1+g3)/30)==0
print('exact symbolic N=4: coefficient=(gamma_1+gamma_3)/30; K^3=-i(gamma_1-gamma_3)/2 PASS')
# Exact Gaussian-integer Liouvillian arithmetic for N=6,8.
# Even rate integers keep both real and imaginary components integral at each step.
from fractions import Fraction

def action_integer_pair(X,Y,H,g):
    n=len(g)
    DX=[[0]*n for _ in range(n)];DY=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            HY=sum(H[i][k]*Y[k][j]-Y[i][k]*H[k][j] for k in range(n))
            HX=sum(H[i][k]*X[k][j]-X[i][k]*H[k][j] for k in range(n))
            c=0 if i==j else (g[i]+g[j])//2
            DX[i][j]=HY-c*X[i][j]
            DY[i][j]=-HX-c*Y[i][j]
    return DX,DY

for M in (3,4):
    n=2*M; H=[[0]*n for _ in range(n)]
    for j in range(n):H[j][j]=j+1
    for j in range(n-1):H[j][j+1]=H[j+1][j]=1
    H[0][n-1]=H[n-1][0]=-1
    g=[2*(j+1) for j in range(n)]
    X=[[0]*n for _ in range(n)];Y=[[0]*n for _ in range(n)];X[0][0]=1
    for k in range(2*M+1):
        assert X[M][M]==0 and Y[M][M]==0,(M,k,X[M][M],Y[M][M])
        X,Y=action_integer_pair(X,Y,H,g)
    exact=Fraction(X[M][M],factorial(2*M+1))
    expected=sum((Fraction(g[a]+g[n-a],factorial(2*M+1))
                  *comb(2*a,a)*comb(2*(M-a),M-a)) for a in range(1,M))
    assert exact==expected,(M,exact,expected)
    print(f'exact integer N={n}: coeff={exact}; predicted={expected}; PASS')
(ROOT/'results'/'r07_symbolic_verification.txt').write_text('PASS: symbolic N4 + Gaussian-integer N6,N8; exact rational equalities\n')
