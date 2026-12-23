#!/usr/bin/env python3
"""Symbolic positivity of a recovery SDP dual over a continuous interval."""
import sympy as s
import json, math
from pathlib import Path
root=Path(__file__).resolve().parents[1]
t=s.symbols('t',real=True); Q=s.Rational
I=s.eye(2); V=s.Matrix([[1-t*t,-2*t],[2*t,1-t*t]])/(1+t*t); O=s.Matrix([[Q(3,5),-Q(4,5)],[Q(4,5),Q(3,5)]])
def vec(A):return s.Matrix(list(A))
def cost(K):return sum((vec(k)*vec(k).T for k in K),s.zeros(4))/4
C0=cost([s.diag(1,Q(4,5)),s.Matrix([[0,Q(3,5)],[0,0]])]);C1=cost([O*s.diag(1,Q(3,5)),O*s.Matrix([[0,Q(4,5)],[0,0]])])
v=vec(V);f0=s.factor((v.T*C0*v)[0]);f1=s.factor((v.T*C1*v)[0]);lam=s.factor(s.diff(f1,t)/(s.diff(f1,t)-s.diff(f0,t)))
C=lam*C0+(1-lam)*C1;z=C*v;Y=(s.Matrix(2,2,list(z))*V.T).applyfunc(s.factor);assert Y==Y.T
S=(s.kronecker_product(Y,I)-C).applyfunc(s.factor);assert (S*v).applyfunc(s.factor)==s.zeros(4,1)
W=s.Matrix.hstack(*(vec(V*A) for A in [s.diag(1,-1),s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-1],[1,0]])]));assert (W.T*W).applyfunc(s.factor)==2*s.eye(3)
B=(W.T*S*W).applyfunc(s.factor)
# Bernstein coefficients after mapping t=a+(b-a)x. Positive coefficients certify positivity.
x=s.symbols('x');a,b=Q(3,10),Q(1,2)
def bernstein(p):
 P=s.Poly(p.subs(t,a+(b-a)*x),x); n=P.degree();return [sum(P.nth(i)*Q(math.comb(k,i),math.comb(n,i)) for i in range(k+1)) for k in range(n+1)]
rows=[]
for k in range(1,4):
 D=s.factor(B[:k,:k].det());num,den=s.fraction(D);nc=bernstein(num);dc=bernstein(den)
 if max(dc)<0: nc=[-v for v in nc];dc=[-v for v in dc]
 assert min(nc)>0 and min(dc)>0,(k,D,min(nc),min(dc))
 rows.append({'order':k,'determinant':str(D),'numerator_bernstein':[str(v) for v in nc],'denominator_bernstein':[str(v) for v in dc]})
assert f0.subs(t,a)>f1.subs(t,a)
(root/'data/r05_symbolic_certificate.json').write_text(json.dumps({'sympy':s.__version__,'interval':['3/10','1/2'],'lambda':str(lam),'minors':rows,'basis_slack':[[str(B[i,j]) for j in range(3)] for i in range(3)]},indent=2)+'\n')
print('Continuous PSD: all 3 leading principal minors positive on [3/10,1/2]; kernel exact. SymPy',s.__version__)
for row in rows:print(row['order'],row['determinant'])
