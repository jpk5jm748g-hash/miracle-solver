#!/usr/bin/env python3
"""Exact Pauli/Chernoff algebra plus independent numerical trace inequalities."""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.linalg import expm

root=Path(__file__).resolve().parents[1]
S0=sp.eye(2);X=sp.Matrix([[0,1],[1,0]]);Z=sp.diag(1,-1)
K=sp.kronecker_product
Zl=K(Z,S0);Xl=K(X,X);Zg=K(Z,Z);Xg=K(S0,X)
for A in [Zl,Xl]:
 for B in [Zg,Xg]: assert A*B-B*A==sp.zeros(4)
assert Zl*Xl+Xl*Zl==sp.zeros(4)
assert Zg*Xg+Xg*Zg==sp.zeros(4)
assert all(M*M==sp.eye(4) for M in (Zl,Xl,Zg,Xg))
# The specific sub-gamma Chernoff optimizer gives log P <= -x exactly.
y,z=sp.symbols('y z',positive=True)
u=z/(y+2*z)
threshold=2*y*z+2*z*z
mgf_majorant=y*y*u*u/(1-2*u)
chernoff=sp.factor(-u*threshold+mgf_majorant)
assert sp.simplify(chernoff+z*z)==0

# 2-rung full matrix Golden--Thompson: logical Hamiltonian does not
# commute with V due to transverse X fields.
I=np.eye(2,dtype=complex); xn=np.array([[0,1],[1,0]],complex); zn=np.diag([1,-1]).astype(complex)
zl=[np.kron(zn,I),np.kron(I,zn)]
xl=[np.kron(xn,I),np.kron(I,xn)]
H=.61*zl[0]@zl[1]+.43*(xl[0]+xl[1])+.17*(zl[0]+zl[1])
V=.26*np.kron(zl[0],zl[0])-.19*np.kron(zl[1],zl[1])
beta=.82
rho_l=expm(-beta*H);rho_l/=np.trace(rho_l)
rho0=np.kron(rho_l,np.eye(4)/4)
evals,U=np.linalg.eigh(rho0)
logrho=(U*np.log(evals))@U.conj().T
A=logrho-2*beta*V
rhs=np.cosh(2*beta*.26)*np.cosh(2*beta*(-.19))
lhs=np.sum(np.exp(np.linalg.eigvalsh(A)))
assert lhs<=rhs+1e-12
assert np.linalg.norm(np.kron(H,np.eye(4))@V-V@np.kron(H,np.eye(4)))>1e-5
out={'encoded_pauli_commutators':'EXACT_ZERO','chernoff_optimizer':str(chernoff),
     'chernoff_target':'-z**2','golden_thompson_lhs':float(lhs),
     'independent_gauge_cosh_rhs':float(rhs),'strict_GT_gap':float(rhs-lhs),
     'logical_coupling_commutator_nonzero':True}
(root/'results'/'r12_symbolic_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('R12 exact Pauli and Chernoff audit PASS; GT gap',rhs-lhs)
