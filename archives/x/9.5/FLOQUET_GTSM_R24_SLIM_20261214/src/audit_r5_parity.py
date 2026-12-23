#!/usr/bin/env python3
"""Exact rational/SymPy audit of all 16 two-qubit Pauli basis projections.
No floating-point operations are used in the algebraic assertions.
"""
import json
from itertools import product
from pathlib import Path
import sympy as s
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-s.I],[s.I,0]]);Z=s.diag(1,-1)
P=[I,X,Y,Z]
S=(s.kronecker_product(I,I)+s.kronecker_product(X,X)+s.kronecker_product(Y,Y)+s.kronecker_product(Z,Z))/2
four=s.eye(4);k=(four-S)/2
assert S*S==four and k*k==k and S.H==S and k.H==k
entries=[]
for i,j in product(range(4),repeat=2):
    A=s.kronecker_product(P[i],P[j]);plus=(A+S*A*S)/2;minus=(A-S*A*S)/2
    Q=s.I*(k*minus-minus*k)
    checks=[plus+minus==A, S*plus*S==plus, S*minus*S==-minus,
        k*plus-plus*k==s.zeros(4),k*minus*k==s.zeros(4),
        (four-k)*minus*(four-k)==s.zeros(4),
        k*(k*minus-minus*k)-(k*minus-minus*k)*k==minus,
        s.I*(k*Q-Q*k)==-minus, Q.H==Q]
    assert all(checks),(i,j,checks)
    entries.append({'pauli_first':i,'pauli_second':j,'checks':len(checks)})
# Exact symbolic Pythagorean rotation for arbitrary off-diagonal E by using
# 1 + (exp(i theta)-1) k with z constrained to the unit circle.
z=s.Symbol('z',nonzero=True)
R=four+(z-1)*k
Rinv=four+(1/z-1)*k
for i,j in product(range(4),repeat=2):
    A=s.kronecker_product(P[i],P[j]);N=(A-S*A*S)/2
    Q=s.I*(k*N-N*k)
    rotated=s.simplify(R*N*Rinv)
    stated=((z+1/z)/2)*N+((z-1/z)/(2*s.I))*Q
    assert s.simplify(rotated-stated)==s.zeros(4)
assert S*k==-k
out={'exact_pauli_basis_cases':len(entries),'checks_per_case':9,
     'exact_polynomial_identity_cases':len(entries),
     'results':'PASS','angle':'z=exp(i theta), z nonzero; norm equality for |z|=1 by unitarity',
     'basis_checks':entries}
p=Path(__file__).resolve().parents[1]/'results'/'symbolic_audit_r5.json'
p.write_text(json.dumps(out,indent=2)+'\n')
print('PASS: 16 Pauli basis cases, 9 projector identities each, 16 exact symbolic rotation identities')
