#!/usr/bin/env python3
"""Exact rational adaptive verification policy search. No iid readout or retry requirement.
Inputs are synthetic uniform conditional bounds, not measured rates.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv,json
D=Path(__file__).resolve().parents[1]/'data'
p=Q('0.991024')-Q('0.0001'); s=Q('0.999'); f=Q('0.001')
def bounds(m,K):
 g=p*s**m; b=(1-p)*f**m; a=g+b; r=1-a
 Y=g*sum(r**j for j in range(K)); B=b*sum(r**j for j in range(K)); R=r**K
 # Expected attempts upper from unconditional rejection conditional bound 1-g.
 C=(1+Q(m,10))*sum((1-g)**j for j in range(K))
 assert Y+B+R==1 and 0<=Y<=1
 # exact induction check
 v=Q(0)
 for _ in range(K):v=g+(1-g-b)*v
 assert v==Y
 return Y,C,B,R
rows=[]; exact=[]
for M in [1000,10**6,10**9,10**12]:
 for target in [Q('0.999'),Q('0.999999')]:
  best=None
  for m in range(1,13):
   for K in range(1,17):
    Y,C,B,R=bounds(m,K); sys=max(Q(0),1-M*(1-Y))
    if sys>=target:
     key=(C,K,m)
     if best is None or key<best[0]:best=(key,m,K,Y,C,B,R,sys)
  assert best is not None
  _,m,K,Y,C,B,R,sys=best
  row={'cells':M,'target':float(target),'readouts':m,'attempts':K,'cell_failure_upper':float(1-Y),'all_success_lower':float(sys),'cost_upper':float(C),'comparison_false_accept':float(B),'comparison_exhaustion':float(R)}; rows.append(row);exact.append({**row,'exact_system_lower':str(sys),'exact_cell_failure_upper':str(1-Y),'exact_cost_upper':str(C)})
with (D/'adaptive_policy.csv').open('w') as fp:w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(D/'adaptive_certificate.json').write_text(json.dumps({'p_floor':str(p),'conditional_s':str(s),'conditional_f':str(f),'crosstalk_budget':'1/10000','search':'m=1..12, K=1..16; exact rational finite search','rows':exact},indent=2));print(json.dumps(rows,indent=2));print('PASS: exact arithmetic, conditional-history recurrence, finite search')
