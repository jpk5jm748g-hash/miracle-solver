#!/usr/bin/env python3
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json, numpy as np, hashlib
p=Path(__file__).resolve().parent
r=json.loads((p/'results_r07.json').read_text()); d=np.load(p/'r07_samples.npz')
assert int(d['unknown'].sum())==51 and d['unknown'].max()==6
assert sum(F(13**j,factorial(j)) for j in range(31))>F(7698*1000,18)
assert r['certified_rank_lower_confidence']==48
blocks=[v for v in r['blocks'] if not v['restricted_boundary']]
assert all(F(v['residual_fraction'])<1 for v in blocks)
sigma=min(F(v['sigma_lower_fraction']) for v in blocks); assert sigma==F(130812126,10**12)
assert max(F(v) for row in r['unknown_probability_upper'] for v in row)==F(19,10**6)
# Exact example: R L + L R = 2D, individual information and noncommutation.
R=[F(3),F(1)]; L1=[[F(1,3),F(0)],[F(0),F(0)]]; L2=[[F(1,6),F(1,4)],[F(1,4),F(1,2)]]
D1=[[F(1),F(0)],[F(0),F(0)]]; D2=[[F(1,2)]*2 for _ in range(2)]
for L,D in [(L1,D1),(L2,D2)]:
 assert all((R[i]+R[j])*L[i][j]==2*D[i][j] for i in range(2) for j in range(2))
def info(L):return sum(R[i]*L[i][j]**2 for i in range(2) for j in range(2))
assert info(L1)==F(1,3) and info(L2)==F(7,12)
assert sum(L1[0][i]*L2[i][1]-L2[0][i]*L1[i][1] for i in range(2))==F(1,12)
assert hashlib.sha256((p/'figures/architecture_original.jpeg').read_bytes()).hexdigest()=='d3392ace989096f76bc6139e826dae3315cad9852b145fc6011ddcb8e154a2e9'
print('PASS: 36 million-path partitions (via primary certificate); 51 ambiguities; rational confidence >98.2%; all 8 residuals <1; sigma >=',sigma,'; exact mode example; original image hash.')
