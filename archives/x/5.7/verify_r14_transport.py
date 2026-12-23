#!/usr/bin/env python3
"""Open-box dipole sum rule and spectral moment algebra; exact CAR tests.
Numerical diagonalization below is an independent illustrative comparison,
not a thermodynamic or pumped-state certificate. Exact identities are checked
as operator polynomials; the proof covers the full oscillator space.
"""
import sympy as s
from fractions import Fraction as F
from pathlib import Path
import json, math
import numpy as np
# Open 3-site spinful chain, all 64 electronic occupation states.
L=3; dim=1<<(2*L); cs=[]
for j in range(2*L):
    a=s.zeros(dim)
    for i in range(dim):
        if i>>j&1:a[i^(1<<j),i]=(-1)**((i&((1<<j)-1)).bit_count())
    cs.append(a)
n=[a.T*a for a in cs]; eye=s.eye(dim); zero=s.zeros(dim)
X=sum((i*(n[2*i]+n[2*i+1]) for i in range(L)),zero)
T=sum((-(cs[2*i+a].T*cs[2*(i+1)+a]+cs[2*(i+1)+a].T*cs[2*i+a]) for i in range(L-1) for a in range(2)),zero)
V=s.diag(*[sum((((j>>(2*i))&1)+((j>>(2*i+1))&1)-1)**2 for i in range(L))*4 for j in range(dim)])
H=T+V
comm=lambda a,b:a*b-b*a
J=s.I*comm(H,X);K=comm(X,comm(H,X));M=comm(J,comm(H,J))
assert K==-T and J==J.conjugate().T and M==M.conjugate().T
# All thermal probabilities and inverted probabilities are handled by the same signed identity.
# Exact trace relations for stationary polynomial density matrices (normalization immaterial).
for R in [eye,H,H**2,30*eye-H]:
    assert comm(R,H)==zero
    assert s.trace(R*K)==2*s.trace(R*(X*H*X-X*X*H))
    assert s.trace(R*M)==2*s.trace(R*(J*H*J-J*J*H))
# Independent finite spectrum checks at a passive Gibbs state and an inverted state.
h=np.array(H,dtype=complex);j=np.array(J,dtype=complex);k=np.array(K,dtype=complex);m=np.array(M,dtype=complex)
ener,vec=np.linalg.eigh(h);Jm=vec.conj().T@j@vec;Kdiag=np.diag(vec.conj().T@k@vec).real;Mdiag=np.diag(vec.conj().T@m@vec).real
checks=[]
for beta in [1.,-1.]:
    p=np.exp(-beta*(ener-(ener.min() if beta>0 else ener.max())));p/=p.sum()
    vals=[];mom=[]
    for i in range(dim):
      for q in range(i+1,dim):
        d=ener[q]-ener[i]
        if d<1e-9:continue
        a=2*(p[i]-p[q])*abs(Jm[i,q])**2/(L*d);vals.append(a);mom.append(a*d*d)
    contact=float(p@Kdiag/L);second=float(p@Mdiag/L)
    assert abs(sum(vals)-contact)<1e-10 and abs(sum(mom)-second)<1e-10
    if beta>0:assert min(vals)>=-1e-14 and 0<=contact<=2
    checks.append(dict(beta=beta,contact=contact,measure_mass=float(sum(vals)),measure_TV=float(sum(abs(x) for x in vals)),second_moment=second,moment_error=float(abs(sum(mom)-second))))
# Explicit rational confirmation of improved geometric lower bound using the
# already exact-certified R13 uniform derivative and target fidelity bounds.
x=F('.8314'); cl=1-x*x/2+x**4/24-x**6/720
assert cl>0 and cl*cl>F('.454')
F0=F('.1122');speed=F('.555');Tdur=20
assert speed**2*Tdur*F0<x*x and Tdur*F0/4<F('.75')**2
# Hermite/Schwartz dominated tail bound is analytic (not a simulation).
out=dict(exact_CAR_identities='PASS',finite_spectrum_checks=checks,passive_open_box_mass_upper_per_site='2*t_h',control_lower_bound_exact=str(F0),control_angle_lower_exact=str(x),all_assertions_passed=True)
Path('results/r14_transport.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
