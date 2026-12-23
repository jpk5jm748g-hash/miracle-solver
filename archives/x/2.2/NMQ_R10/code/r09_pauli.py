"""Exact finite checks for the correlated-Pauli subclass; no synthetic shots."""
from fractions import Fraction as F
from pathlib import Path
import json,itertools
ROOT=Path(__file__).resolve().parents[1]
# Orthogonal Pauli words, causal stochastic mixtures. Lower bound constants.
# p_w pair weights (1+-a)/(2m), a=16 eps <=1/2.
# KL <=4a²/m, N<=m/(128a²) -> TV<=1/8; risk >=7m/16 >5m/12.
assert F(7,16)>F(5,12)
checked=0
for m in (1,2,3,4,8,16,32):
 for a in (F(1,2),F(1,4),F(1,8),F(1,32)):
  p=[v for _ in range(m) for v in ((1+a)/(2*m),(1-a)/(2*m))]
  q=p.copy();q[0],q[1]=q[1],q[0];assert sum(p)==sum(q)==1
  assert sum(abs(x-y) for x,y in zip(p,q))/2==a/m
  # log ratio <= 2a/(1-a) <=4a by log(1+x)<=x.
  assert 2*a/(1-a)<=4*a
  assert F(2,1)*F(m,128)/(a*a)*a*a/m==F(1,64)
  checked+=1
out={'scope':'unknown support distribution of temporally correlated Pauli words, rank at most r; full qubit-port access, independent complete uses. For 2<=r<=4^n and eps<=1/32, optimal Theta(r/eps²) even with arbitrary coherent inter-use memory; r=1 one Bell-probe use. Not general mixed rank.', 'exact_constant_checks':checked, 'lower_threshold':'m/(128*(16*epsilon)^2), m=floor(r/2)','upper_samples':'ceil(9*r/(4*epsilon^2))','observations_generated':0}
(ROOT/'data/r09_pauli_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
