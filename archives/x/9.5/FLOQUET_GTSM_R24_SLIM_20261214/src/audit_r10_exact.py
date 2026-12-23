#!/usr/bin/env python3
"""Exact symbolic finite-matrix checks for the R10 GKSL square ledger."""
import json
from pathlib import Path
import sympy as s
I=s.I
P0=s.eye(2)
X=s.Matrix([[0,1],[1,0]])
Y=s.Matrix([[0,-I],[I,0]])
Z=s.diag(1,-1)
sm=s.Matrix([[0,1],[0,0]])
K=s.kronecker_product
H=s.Rational(3,5)*K(X,P0)+s.Rational(2,7)*K(Z,P0)
B=K(P0,sm)
E=s.Rational(1,11)*K(Z,X)
F=B+E
V=s.Rational(1,13)*K(Y,Y)
R=s.Matrix([[1,I,0,0],[-I,2,3,0],[0,3,1,0],[0,0,0,2]])
def com(A,B): return A*B-B*A
def diss(F,R):
    A=F.H*F
    return F*R*F.H-(A*R+R*A)/2
def adj(F,A):
    G=F.H*F
    return F.H*A*F-(G*A+A*G)/2
square=(diss(F,R)-diss(B,R))-(B*R*E.H+E*R*B.H+E*R*E.H-(B.H*E+E.H*B+E.H*E)*R/2-R*(B.H*E+E.H*B+E.H*E)/2)
comm_id=adj(F,H)-(F.H*com(H,F)+com(F.H,H)*F)/2
projection=K(P0,s.Rational(1,2)*s.Matrix([[F[0,0]+F[2,2],F[0,1]+F[2,3]],[F[1,0]+F[3,2],F[1,1]+F[3,3]]]))
assert square==s.zeros(4)
assert comm_id==s.zeros(4)
assert projection==B
assert com(H,B)==s.zeros(4)
assert com(H,E)!=s.zeros(4)
assert com(H,V)!=s.zeros(4)
res={'GKSL_exact_expansion':True,'adjoint_commutator_identity':True,'gauge_projection_B_exact':True,'B_commutes_logical_energy':True,'E_breaks_commutant':True,'V_breaks_commutant':True,'status':'PASS; exact rational symbolic arithmetic'}
p=Path(__file__).resolve().parent.parent/'results'/'r10_symbolic.json'
p.write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
