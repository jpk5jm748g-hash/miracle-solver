#!/usr/bin/env python3
"""R60 independent finite-size physical-clock and quantitative FK interface verifier.
Analytic general-dimension proof is in R60_ADDITION.tex; these are exact-shape
finite checks and floating point spectral diagnostics, not a general proof oracle.
"""
import json
from pathlib import Path
import numpy as np
from fractions import Fraction
from math import pi, cos
B=Path(__file__).resolve().parent
I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Z=np.diag([1.,-1.]).astype(complex)
Had=np.array([[1,1],[1,-1]],dtype=complex)/np.sqrt(2)
P0=np.diag([1,0]).astype(complex);P1=np.diag([0,1]).astype(complex)
kron=lambda *m: __import__('functools').reduce(np.kron,m)
# Work ordering: witness W, scratch S, flag O. Two clean ancillas, w=1, a=2.
Nwork=8;Nclock=4; T=2; a=2; b=a+1
U1=kron(I2,Had,I2)
CNOT=np.eye(8,dtype=complex)
for z in range(8):
  w=(z>>2)&1; s=(z>>1)&1; out=z&1
  target=(w<<2)|(s<<1)|(out^s)
  CNOT[target,z]=1
  if target!=z: CNOT[z,z]=0
U2=CNOT
assert np.allclose(U1.conj().T@U1,np.eye(8))
assert np.allclose(U2.conj().T@U2,np.eye(8))
assert not np.allclose(U1@U2,U2@U1)
Us=[U1,U2]
# Check physical actual local transition projectors: 00<->10 and 10<->11.
phys=np.eye(4,dtype=complex)
def projclock(idx):
  e=np.zeros((4,4),complex);e[idx,idx]=1;return e
Pclock=projclock(1)
def link_h(i,j,U):
  out=0.5*(kron(projclock(i)+projclock(j),np.eye(8))-kron(np.outer(phys[j],phys[i]),U)-kron(np.outer(phys[i],phys[j]),U.conj().T))
  return out
Hp1=link_h(0,2,U1);Hp2=link_h(2,3,U2)
assert np.linalg.norm(Hp1@Hp1-Hp1)<1e-12
assert np.linalg.norm(Hp2@Hp2-Hp2)<1e-12
assert np.linalg.norm(Hp1@Hp2-Hp2@Hp1)>0.01
# c1=0 for unary initial t=0 (clock index 0), c2=1 for final t=2 (clock index 3).
Qbad=kron(I2,np.eye(4)-kron(P0,P0))
Rout=kron(I2,I2,P0)
Hin=kron(projclock(0)+projclock(1),Qbad)
Hout=kron(projclock(1)+projclock(3),Rout)
Hc=kron(Pclock,np.eye(8))
J=16*b*b*(T+1)**3
M=J*(2*T-1)+a+1
H=J*(Hp1+Hp2+Hc)+Hin+Hout
assert J==3888 and M==11667
# Direct construction of the true valid history unitary and projection.
valid_clock=[0,2,3]
Ucum=[np.eye(8),U1,U2@U1]
Hist=np.zeros((32,8),complex)
for k,ci in enumerate(valid_clock):
  Hist[ci*8:(ci+1)*8,:]=Ucum[k]/np.sqrt(3)
assert np.linalg.norm(Hist.conj().T@Hist-np.eye(8))<1e-12
Bop=Hin+Hout
compressed=Hist.conj().T@Bop@Hist
lambdacompressed=float(np.linalg.eigvalsh(compressed)[0])
assert lambdacompressed >= 1/(8*(T+1))-1e-10
# Explicit physical full eigenspectrum NO: output from scratch Had + controlled flip is 1/2 on clean scratch, all witnesses.
scratch0=np.array([1,0]);witness0=np.array([1,0]);flag0=np.array([1,0]);
initial=kron(witness0,scratch0,flag0)
ending=U2@U1@initial
reject=float(np.real(ending.conj()@Rout@ending))
assert abs(reject-.5)<1e-12
emin_no=float(np.linalg.eigvalsh(H)[0]);lower=1/(16*(T+1))
assert emin_no >= lower-1e-9,(emin_no,lower)
# Dirichlet sine trial for t=1 and null boundary.
trial=np.zeros(32,dtype=complex)
trial[2*8:3*8]=U1@initial
trial/=np.linalg.norm(trial)
sine_energy=float(np.real(trial.conj()@H@trial))
expected=J*(1-cos(pi/T))
assert abs(sine_energy-expected)<1e-8
assert emin_no<=sine_energy+1e-8
# YES altered two-gate verifier: scratch X then CNOT -> flag 1 always.
Uyes1=kron(I2,X,I2);Uyes2=U2
Hyes=J*(link_h(0,2,Uyes1)+link_h(2,3,Uyes2)+Hc)+Hin+Hout
init=kron(witness0,scratch0,flag0)
amp=np.zeros(32,complex)
for idx,unit in zip(valid_clock,[np.eye(8),Uyes1,Uyes2@Uyes1]):
  amp[idx*8:(idx+1)*8]=unit@init/np.sqrt(3)
yes_hist_E=float(np.real(amp.conj()@Hyes@amp))
assert abs(yes_hist_E)<1e-9
emin_yes=float(np.linalg.eigvalsh(Hyes)[0])
assert -1e-9 <= emin_yes <= 1e-8
# Paper constants and finite-instance normalized thresholds.
NO_min=Fraction(1,16*(T+1)*M)
YES_max=Fraction(1,100*(T+1)*M)
assert NO_min-YES_max==Fraction(21,400*(T+1)*M)
assert Fraction(1,32*(T+1)*M)-Fraction(1,200*(T+1)*M)==Fraction(21,800*(T+1)*M)
# Sine trial exact T=2 yields J. 2..50 bounds independently checked.
for time in range(2,51):
  lam=1-cos(pi/time)
  assert lam <= pi*pi/(2*time*time)+1e-12
  # eigenvalue of the finite Dirichlet path Laplacian
  L=np.diag([1.]* (time-1))
  for t in range(time-2): L[t,t+1]=L[t+1,t]=-.5
  assert abs(np.linalg.eigvalsh(L)[0]-lam)<1e-11
# Machine-readable evidence and boundaries.
result={
 'version':'R60','status':'PASS','instance':'w=1 a=2 T=2, U1=H(scratch), U2=CNOT(scratch->flag)',
 'locality_max':5,'physical_qubits':5,'physical_dimension':32,'positive_projector_checks':True,
 'clock_legal_dimension':24,'illegal_dimension':8,'J':J,'M':M,
 'no_acceptance_max':'1/2','yes_acceptance':'1',
 'initialization_rejection_compression_min':repr(lambdacompressed),
 'NO_full_matrix_ground_energy':repr(emin_no),
 'NO_analytic_unscaled_lower':str(Fraction(1,16*(T+1))),
 'NO_normalized_lower':str(NO_min),
 'YES_full_matrix_ground_energy':repr(emin_yes),
 'YES_history_energy':repr(yes_hist_E),
 'YES_normalized_upper':str(YES_max),
 'normalized_separation_lower':str(NO_min-YES_max),
 'sine_trial_energy':repr(sine_energy),
 'sine_trial_exact_value':'J=3888',
 'all_T_dirichlet_checks':49,
 'noncommuting_gate_and_propagation_operators':True,
 'rationalization':'analytic R58 affine repair; fixed 5-local gate approximants',
 'general_constant_relative_gap_QPCP':'NOT_CLOSED'
}
(B/'R60_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2)+'\n')
print('R60_PASS',json.dumps({k:result[k] for k in ['J','M','NO_full_matrix_ground_energy','NO_analytic_unscaled_lower','NO_normalized_lower','sine_trial_energy']},indent=2))
