#!/usr/bin/env python3
"""Exact symbolic/rational spot checks for the analytic R5 all-d theorems.
These finite checks do not themselves establish the all-d quantifier: proofs are in Main.tex.
"""
import json
from fractions import Fraction
from pathlib import Path
import sympy as sp

I=sp.I
X=sp.Matrix([[0,1],[1,0]])
Y=sp.Matrix([[0,-I],[I,0]])
Z=sp.diag(1,-1)
pauli_cases=0
for sx in (-1,1):
 for sy in (-1,1):
  for sz in (-1,1):
   A=sx*X+sy*Y+sz*Z
   assert sp.simplify(A*A-3*sp.eye(2))==sp.zeros(2,2)
   assert sp.trace(A)==0
   assert sp.simplify(sp.trace(A*A)-6)==0
   Q=(sp.eye(2)+A/sp.sqrt(3))/2
   assert sp.simplify(Q*Q-Q)==sp.zeros(2,2)
   assert sp.simplify(sp.trace(Q)-1)==0
   pauli_cases+=1

res=[]
for d in (3,5,7,9,11):
 R=sp.zeros(d)
 for j in range(d):R[(-j)%d,j]=1
 assert R*R==sp.eye(d)
 assert sp.trace(R)==1
 assert (sp.eye(d)+R).rank()==(d+1)//2
 r=sp.Rational(1,d+1)
 Q=((1-r)/d)*sp.eye(d)+r*R
 assert sp.trace(Q)==1
 assert (Q-sp.Rational(2,d+1)*(sp.eye(d)+R)/2)==sp.zeros(d,d)
 assert Q.rank()==(d+1)//2
 assert sp.trace(Q*Q)==sp.Rational(2,d+1)
 # Exact modular audit of the single surviving trace term Tr(U_pq^dag R):
 inv2=pow(2,-1,d)
 for p in range(d):
  for q in range(d):
   sol=[j for j in range(d) if (2*j+p)%d==0]
   assert sol==[(-p*inv2)%d]
   assert (q*(sol[0]+p)-q*p*inv2)%d==0
 # For odd d the displaced parity operators R_h are Hilbert-Schmidt orthogonal.
 # Their trace is a finite geometric sum with frequency 2(e-b); if a != c
 # the translated output has no diagonal, else sum is d iff b=e.
 for a in range(d):
  for b in range(d):
   for c in range(d):
    for e in range(d):
     if (2*(a-c))%d==0:
      assert a==c
      if 2*(e-b)%d==0:assert b==e
 # Identity for projector overlap is verified exactly over rational numbers.
 k=Fraction(d+1,2)
 assert (Fraction(d+2,4)) < k
 H_off=(Fraction(1)-r*r)/d**3
 assert sp.simplify(H_off/(Fraction(2,d*(d+1))**2)-Fraction(d+2,4))==0
 res.append({'d':d,'rank_endpoint':(d+1)//2,'endpoint_purity':f'2/{d+1}',
             'parity_orbit_size':d*d,'overlap_subspace_projectors':str(Fraction(d+2,4))})

output={'status':'ALL EXACT FINITE TESTS PASSED','d2_pauli_sign_phases':pauli_cases,
        'odd_dim_checks':res,
        'global_proof':'Main.tex all-d proofs; finite symbolic tests are regression only'}
out=Path(__file__).resolve().parents[1]/'certificates'/'r5_exact_checks.json'
out.write_text(json.dumps(output,indent=2))
print(json.dumps(output,indent=2))
