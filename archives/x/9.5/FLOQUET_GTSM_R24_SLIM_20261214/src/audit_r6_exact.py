#!/usr/bin/env python3
"""Exact SymPy (integer/rational) verification of R6 local operator algebra."""
from sympy import Matrix,eye,I,KroneckerProduct,Trace,simplify
import json
from pathlib import Path
x=Matrix([[0,1],[1,0]])
y=Matrix([[0,-I],[I,0]])
z=Matrix([[1,0],[0,-1]])
e=eye(2); E=eye(4)
def kron(a,b):return Matrix(KroneckerProduct(a,b))
C=Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
logicalZ=kron(z,e);logicalX=kron(x,x)
gaugeZ=kron(z,z);gaugeX=kron(e,x)
assert C*C.T==E
assert C*kron(z,e)*C.T==logicalZ
assert C*kron(x,e)*C.T==logicalX
assert C*kron(e,z)*C.T==gaugeZ
assert C*kron(e,x)*C.T==gaugeX
for A,B in [(logicalX,gaugeX),(logicalX,gaugeZ),(logicalZ,gaugeX),(logicalZ,gaugeZ)]:assert A*B==B*A
assert logicalX*logicalZ==-logicalZ*logicalX
assert gaugeX*gaugeZ==-gaugeZ*gaugeX
for H in [logicalX,logicalZ,logicalX+2*logicalZ,logicalZ+logicalX*logicalZ*I]:
    for F in [gaugeZ,gaugeX]:assert H*F==F*H
# Hilbert--Schmidt equality for Hermitian H,F not commuting.
H=logicalZ+logicalX
F=kron(x,e)
comm=F*H-H*F
adj=-(F*comm-comm*F)/2
left=Trace(H*adj).doit()
right=-Trace(comm.H*comm).doit()/2
assert simplify(left-right)==0
report={'status':'PASS','exact_CNOT_conjugation_identities':4,'exact_local_commutator_checks':8,
        'exact_Hilbert_Schmidt_necessary_identity':str(left),
        'noncommuting_gauge_anticommutator_zero':True}
p=Path(__file__).resolve().parent.parent/'results'/'symbolic_audit_r6.json'
p.write_text(json.dumps(report,indent=2),encoding='utf8')
print(json.dumps(report,indent=2))
