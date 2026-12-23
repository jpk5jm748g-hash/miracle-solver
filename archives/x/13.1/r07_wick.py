"""Finite-circle Wick-ordered local phi^4_2; full continuum residual bound.
External mathematical input: established finite-volume self-adjoint construction.
No spatial lattice or smeared cosine; reference is free-energy constrained.
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,comb
import json
import numpy as np
from scipy.linalg import expm
from r04_field import sqrt_up
P=Path(__file__).parent
T=F(1,10); lam=F(1,100); E=F(1,100000); C=F(9,8) # 27/(8*pi) <=9/8
# HS bound for Wick kernel including momentum conservation; all modes, not a UV sample.
def sector(n):
    return C*sum((comb(4,q)*sqrt_up(F(factorial(n)*factorial(n+4-2*q),factorial(n-q)**2)) for q in range(min(4,n)+1)),F(0))
C0=sector(0); C4=sector(4)
def atan_bounds(q,n):
    z=F(1,q);s=sum(((-1)**j*z**(2*j+1)/F(2*j+1) for j in range(n)),F(0));t=s+(-1)**n*z**(2*n+1)/F(2*n+1);return min(s,t),max(s,t)
a,b=atan_bounds(5,32); f,h=atan_bounds(239,12); plo=16*a-4*h; phi=16*b-4*f
s24_hi=sqrt_up(F(24),10**16);s24_lo=s24_hi-F(1,10**16)
alo=lam*s24_lo/(8*phi);ahi=lam*s24_hi/(8*plo);blo=4+lam*72/(8*phi);bhi=4+lam*72/(8*plo)
# Matrix elements from ladder action: <4|a^dagger^4|0>=sqrt(24), <4|6 a^dagger^2 a^2|4>=72.
S=10**15; A=F(round((alo+ahi)*S/2),S); B=F(round((blo+bhi)*S/2),S)
materr=max(abs(A-alo),abs(A-ahi))+max(abs(B-blo),abs(B-bhi));assert materr<F(1,10**14)
# For input P psi (unnormalized), |v4(0)| <= sqrt(E/4), |v4(s)| <= that + s * a_hi.
res=lam*(T*C0+C4*(T*sqrt_up(E/4)+ahi*T*T/2));reset=sqrt_up(E)+E/2
# Strang: D=diag(0,B), off-diagonal A X. Exact nested commutator norms AB^2 and 2 A^2 B.
alg=T**3*(A*B**2/24+A*A*B/6); ideal=reset+res+T*materr+alg;eta=F(1,10**6);total=ideal+3*eta
assert total<F(1,100)
# QASM has 3 primitive rotations; r_z global phase is irrelevant on decoded channel.
def rz(x):return f'{x.numerator}.0/{x.denominator}.0'
qasm='OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[1] q;\n'+f'rz({rz(-B*T/2)}) q[0];\nrx({rz(2*A*T)}) q[0];\nrz({rz(-B*T/2)}) q[0];\n'
(P/'wick_local_r07.qasm').write_text(qasm)
# Numeric finite-matrix diagnostic only (not full continuum or hardware).
M=np.array([[0,float(A)],[float(A),float(B)]],complex);D=np.diag([1.,np.exp(-.5j*float(T*B))]);X=np.array([[0.,1.],[1.,0.]]);U=D@expm(-1j*float(T*A)*X)@D; exact=expm(-1j*float(T)*M);err=float(np.linalg.norm(U-exact,2));assert err<float(alg)+1e-13
prob=float(abs(exact[1,0])**2);assert prob>0
# Independent zero-mode combinatorial ladder check for 0 and 4 occupations.
for n in (0,4):
 for q in range(min(n,4)+1):
  m=n;prod=1
  for _ in range(q):prod*=m;m-=1
  for _ in range(4-q):m+=1;prod*=m
  assert prod==factorial(n)*factorial(n+4-2*q)//factorial(n-q)**2
# Explicit ultraviolet l2 bound: squared tail <= 4 C^2 K^(-1/4); report conservative K=2^8 and 2^16.
def ceil(x,s=10**15):return F(-(-x.numerator*s//x.denominator),s)
out={'model':'circle 2pi, m=1; local H=H0+lambda integral :phi(x)^4: dx, circle vacuum subtraction','lambda':str(lam),'T':str(T),'input_reference_energy':'H0, not H','E':str(E),'retained_states':['vacuum','four zero-momentum bosons'],'dimension':2,'qubits':1,'matrix_rational':[["0",str(A)],[str(A),str(B)]],'kernel_HS_upper':str(C),'sector_0_upper':str(C0),'sector_4_upper':str(C4),'initial_projection_reset':str(reset),'full_continuum_residual_upper':str(ceil(res)),'matrix_error_upper':str(ceil(materr)),'strang_error_upper':str(ceil(alg)),'ideal_error_upper':str(ceil(ideal)),'ideal_error_decimal':float(ceil(ideal)),'logical_gates':3,'eta_hypothetical':str(eta),'total_error_upper':str(ceil(total)),'total_error_decimal':float(ceil(total)),'per_gate_budget':float((F(1,100)-ideal)/3),'numeric_finite_operator_error':err,'numeric_vacuum_transition_probability':prob,'scope':'whole free-mean-energy class, nonzero local quartic coupling, very low input energy and short time; ideal Fock encoding/reset/decoding; known self-adjointness, not new QFT existence theorem or all energies/dimensions'}
(P/'r07_wick.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
