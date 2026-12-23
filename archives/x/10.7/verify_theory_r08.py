#!/usr/bin/env python3
"""Exact finite illustrations of injective conditional packing and abort theorem.
Quantum proof is in manuscript; finite checks do not replace it."""
from itertools import product
from fractions import Fraction as F
from math import log,log1p,ceil
from pathlib import Path
import json
# For every small setting sequence and every valid score/A string: injectivity given settings.
cases=0
for n in range(1,7):
 for u in product(range(2),repeat=n):
  T=sum(u);cap=T+1; seen=set()
  for a in product(range(2),repeat=n):
   for w in product(range(2),repeat=T):
    W=iter(w);D=tuple((ai,next(W) if ui else 0) for ai,ui in zip(a,u))
    X=a+w+(0,)*(cap-T)
    assert X not in seen;seen.add(X)
    j=iter(X[n:n+T]);assert D==tuple((ai,next(j) if ui else 0) for ai,ui in zip(X[:n],u));cases+=1
# Exhaust all 2x2 classical substate tables with counts 0..3, including correlated side info.
# For each removed substate 0<=F<=R check D(R-F,U marginal)<=D(R,U marginal)+tr F.
def dist(a):return sum(abs(F(a[i][j])-F(a[0][j]+a[1][j],2)) for i in range(2) for j in range(2))/2
abort_cases=0
for r in product(range(4),repeat=4):
 R=(r[:2],r[2:]);e=dist(R)
 for f in product(*(range(v+1) for v in r)):
  A=((r[0]-f[0],r[1]-f[1]),(r[2]-f[2],r[3]-f[3]))
  assert dist(A)<=e+sum(f);abort_cases+=1
assert dist(((1,0),(0,0)))/2==F(1,4)
# IID zero failures, illustrative only; adversarial/WCET guarantee not implied.
zero_fail_95=ceil(log(.05)/log1p(-2**-37))
report=dict(packing_cases=cases,abort_substates=abort_cases,uniform_bit_select_zero_trace_distance='1/4',iid_zero_failures_95_percent_sessions=zero_fail_95,scope='Finite exact illustrations plus illustrative IID sample-size calculation; no physical fault probability inference.')
Path(__file__).with_name('verification_theory_r08.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
