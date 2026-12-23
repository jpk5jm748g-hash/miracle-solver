#!/usr/bin/env python3
"""R55 ancillary full-matrix and exact-rational checks.
The analytic matrix-Laplace theorem in the manuscript is the proof; finite
checks are independent reproducibility audits and not a proof by sampling.
"""
import json, math
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import expm

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)

def mineig(A): return float(np.linalg.eigvalsh((A+A.conj().T)/2).min())
def maxeig(A): return float(np.linalg.eigvalsh((A+A.conj().T)/2).max())
def check(A,eps=1e-9): assert mineig(A)>=-eps, mineig(A)

delta=Q(1,16)
eps=delta/16
eta=2*delta/5
assert eps==Q(1,256) and eta==Q(1,40)
assert delta-eta-eps==Q(43,80)*delta
assert eta*Q(5,32)==eps
assert Q(5,32)+Q(1,2)==Q(21,32)

# The sharp scalar inequality underlying the noncommutative chord/Lieb bound.
max_chord_error=0.0
max_mgf_excess=0.0
for x in np.linspace(0,1,41):
    for theta in np.linspace(-2,2,61):
        chord=(1-x)+x*np.exp(theta)
        max_chord_error=max(max_chord_error,float(np.exp(theta*x)-chord))
        max_mgf_excess=max(max_mgf_excess,float(np.log(chord)-theta*x-theta*theta/8))
assert max_chord_error<2e-13 and max_mgf_excess<2e-13

# Fixed noncommuting R54 family, now rounded into an explicit finite equal-weight list.
rng=np.random.default_rng(551117)
trials=[]
for N in [1,2,3]:
    D=2**N
    M=math.ceil(128*(N+3)*math.log(2)/float(delta**2))
    if N==1:
        F=(I+(X+Z)/math.sqrt(2))/2
        gbase=Q(5,32).__float__()*I+F/2
        Eplus=gbase+X/64; Eminus=gbase-X/64
        V=I
        adjF=F
    else:
        # CNOT on logical first qubit and first ancilla; remaining sites are idle.
        CX=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
        U=CX if N==2 else np.kron(CX,np.eye(2**(N-2),dtype=complex))
        assert U.shape==(D,D)
        F=(I+(X+Z)/math.sqrt(2))/2
        rest=np.eye(2**(N-1),dtype=complex)
        adjF=U@np.kron(F,rest)@U.conj().T
        aX=U@np.kron(X,rest)@U.conj().T
        gbase=5/32*np.eye(D)+adjF/2
        Eplus=gbase+aX/64; Eminus=gbase-aX/64
        # Logical V appends all-zero ancilla, then applies U.
        V=U[:,[0,2**(N-1)]]
    K=(Eplus+Eminus)/2
    C=3/32*np.eye(D)+adjF/2
    Ulogical=5/32*np.eye(2)+F/2
    check(Eplus);check(np.eye(D)-Eplus);check(Eminus);check(np.eye(D)-Eminus)
    assert np.linalg.norm(Eplus@Eminus-Eminus@Eplus)>1e-4
    assert mineig(K-C)>=float(delta)-1e-10
    assert mineig(Ulogical-V.conj().T@K@V)>-1e-10
    # Sample the explicit finite ± ensemble with n=M. This tests the actual
    # equal-weight physical list, not a separate effective matrix.
    nplus=int(rng.binomial(M,0.5))
    counts=[nplus,M-nplus]
    Km=(1-float(eta))*(nplus*Eplus+(M-nplus)*Eminus)/M
    error=np.linalg.norm((nplus*Eplus+(M-nplus)*Eminus)/M-K,ord=2)
    assert error <=float(eps)
    check(Km-C-float(Q(43,80)*delta)*np.eye(D))
    check(Ulogical -V.conj().T@Km@V)
    trials.append({'physical_qubits':N,'M':M,'plus_count':nplus,
                   'minus_count':M-nplus,'sample_norm_error':error,
                   'global_soundness_margin':mineig(Km-C),
                   'logical_completeness_margin':mineig(Ulogical-V.conj().T@Km@V)})

# Finite-dimensional exact operator overshoot-repair verification.
kappa=Q(1,100)
alpha=kappa/(Q(5,32)+kappa)
assert 0<alpha<delta+kappa
F=(I+(X+Z)/math.sqrt(2))/2
K=(5/32+float(kappa))*I+F/2
Ch=3/32*I+F/2
Uh=5/32*I+F/2
Kd=(1-float(alpha))*K
check(Uh-Kd)
check(Kd-Ch-(float(Q(1,16)+kappa-alpha))*I)

result={
 'title':'QPCP R55: bounded-effect equal-weight localization',
 'date_kst':'2026-11-17',
 'exact_delta':'1/16',
 'epsilon':'1/256','damping_eta':'1/40',
 'soundness_guarantee_fraction_of_delta':'43/80',
 'term_formula':'ceil(128 (N+3) ln(2) / delta^2)',
 'noncommuting_physical_examples':trials,
 'scalar_chord_max_violation':max_chord_error,
 'scalar_Hoeffding_mgf_max_violation':max_mgf_excess,
 'completeness_overshoot_repair_alpha':str(alpha),
 'random_sample_validation':'PASS (not proof of all-dimensional theorem)',
 'matrix_bound_proof':'R55_ADDITION.tex, matrix chord + scalar Hoeffding + Lieb Laplace',
 'general_qma_hard_quantum_pcp':'NOT CLOSED'
}
Path(__file__).with_name('R55_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
