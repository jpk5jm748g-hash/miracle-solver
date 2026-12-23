#!/usr/bin/env python3
"""Independent R07 elementary probability, algebra, and two-pair Bell checks."""
import json, pathlib, math, random
from math import comb
import numpy as np
P=pathlib.Path(__file__).resolve().parent.parent
D=json.loads((P/'data/results_r07.json').read_text())
S=0

def check(condition,message):
 global S
 assert condition,message
 S+=1

# Exact geometric law and independent finite double sum
for p in [0.12, 0.25, 0.63]:
    probzero=p/(2-p)
    probtail=sum(2*p*(1-p)**k/(2-p) for k in range(1,400))
    check(abs(probzero+probtail-1)<1e-11, 'difference law normalization')
    a=0.72
    exact=p*(1+(1-p)*a)/((2-p)*(1-(1-p)*a))
    # direct distribution sum, not the closed formula
    direct=sum((p*(1-p)**(i-1))*(p*(1-p)**(j-1))*a**abs(i-j)
               for i in range(1,300) for j in range(1,300))
    check(abs(direct-exact)<1e-11, 'pair wait independent sum')
    Emax=(3-2*p)/(p*(2-p))
    Emin=1/(p*(2-p))
    check(abs(Emax-(2/p-Emin))<1e-12, 'max of geometric means')

# Verify closed-form geometric waiting expectation with a second equivalent formula.
for case in D['cases']:
  p=case['p_true_herald_per_trial']
  tau=D['input']['attempt_period_s'];T2=D['input']['coherence_T2_s']; a=math.exp(-tau/T2)
  independent=(p/(2-p))*(1+2*(1-p)*a/(1-(1-p)*a))
  check(abs(independent-case['V_mem_exact'])<1e-11, 'equivalent visibility')
  check(0<case['V_mem_exact']<=1, 'visible range')
  check(0<=case['pair_event_error_upper']<=1, 'union range')

# Majority syndrome exact binomial tails + event bound calculations
Q=D['input']['native_gate_locations_per_R06_four_check_round'];r=D['input']['native_fault_probability_per_location']
q_m=D['input']['syndrome_classical_readout_flip_probability']
for R_str,s in D['verification_round_bounds'].items():
  R=int(R_str)
  prob=sum(comb(R,k)*q_m**k*(1-q_m)**(R-k) for k in range((R+1)//2,R+1))
  check(abs(4*prob-s['syndrome_majority_error_upper'])<1e-13,'binomial majority')
  bound=comb(Q,2)*r*r+R*Q*r+4*prob
  check(abs(bound-s['total_decoding_error_bound'])<1e-13,'full verifying bound')
check(min(D['verification_round_bounds'],key=lambda k:D['verification_round_bounds'][k]['total_decoding_error_bound'])=='3','majority optimum')

# Two entangled pairs, dephased one memory, Bell projection on middle two.
Bell=np.array([1,0,0,1],complex)/math.sqrt(2)
Z=np.diag([1,-1]);I=np.eye(2)
psi=np.kron(Bell,Bell).reshape(2,2,2,2)
Zpsi=np.einsum('ae,ebcd->abcd',Z,psi)

def post(phi):
   return np.einsum('bc,abcd->ad',Bell.reshape(2,2).conj(),phi).reshape(4)
for V in [0.01,0.10,0.45,0.9,1.0]:
    pp=(1-V)/2
    a0=post(psi);a1=post(Zpsi)
    unnormalized=(1-pp)*np.outer(a0,a0.conj())+pp*np.outer(a1,a1.conj())
    unnormalized/=np.trace(unnormalized)
    fid=np.real(Bell.conj() @unnormalized@Bell)
    check(abs(fid-(1+V)/2)<1e-14,'Bell swap memory coherence fidelity')

# Essential non-scaling fault result for fixed local Pauli error, including at N=1.
for e in [.001,.02,.09]:
 for N in [1,8,40,400]:
  V=(1-2*e)**N
  check(0<=V<=1,'end-to-end coherence channel')
  # even/odd parity generating identity
  p_odd=(1-V)/2
  if N<50:
   odd_direct=sum(comb(N,k)*e**k*(1-e)**(N-k) for k in range(1,N+1,2))
   check(abs(p_odd-odd_direct)<1e-12,'odd parity sum')

(P/'data/TEST_R07.txt').write_text(f'PASS: {S} deterministic R07 independent checks, including numpy density-matrix Bell swap.\n')
print((P/'data/TEST_R07.txt').read_text().strip())
