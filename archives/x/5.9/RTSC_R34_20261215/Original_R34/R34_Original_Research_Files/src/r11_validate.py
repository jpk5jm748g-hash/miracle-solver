#!/usr/bin/env python3
"""Deterministic numerical regression for R11; not a formal interval arithmetic prover."""
from pathlib import Path
import json,math
B=Path(__file__).resolve().parent.parent;R=B/'results'
data=json.loads((R/'r11_moment_vertex.json').read_text())
assert len(data['finite_q'])==14
assert data['property_tests']==2500
for row in data['finite_q']:
 assert row['delta_chi_moment_lower']-1e-10 <=row['delta_chi_lindhard']<=row['delta_chi_moment_upper']+1e-10
 assert row['screened_to_Einstein_lower']-1e-10<=row['screened_to_Einstein_exact_grid']<=row['screened_to_Einstein_upper']+1e-10
sens=json.loads((R/'r11_vertex_feedback_check.json').read_text())
assert max(x['absolute_difference'] for x in sens['data'])<5e-11
scan=[json.loads(l) for l in (R/'r11_grid_scan.jsonl').read_text().splitlines()]
expected={24:(.9834988288955813,.9211449507510948,.908402871548194),
          32:(1.0269571014383891,.9631243845343971,.9486592300922418),
          40:(1.0200562808236293,.9563487443457523,.9421611797609858),
          48:(1.0141214814853372,.9505554045830769,.9368396745119798),
          64:(1.0181003771767363,.9544335140497495,.9404268822921115)}
for N,(full,even,odd) in expected.items():
 for sector,mu,target in [('full',0,full),('even',.12,even),('odd-even',0,odd)]:
  matches=[x for x in scan if x['N']==N and x['M']==6 and x['sector']==sector and x['mu_star']==mu]
  assert len(matches)==1, (N,sector,len(matches))
  assert abs(matches[0]['eigenvalue']-target)<1e-8
p=json.loads((R/'r11_perron_bounds.json').read_text())
assert len(p)==3
for x in p:
 val=expected[x['N']][0]
 assert x['leading_eigenvalue_collatz_lower_numeric']-1e-5 < val < x['leading_eigenvalue_collatz_upper_numeric']+1e-5
c=json.loads((R/'r11_perron_schur_infinite.json').read_text())
assert c['conditional_schur_margin']>0.005
assert c['computed_collatz_upper']<1
print('R11 REGRESSION PASS: 14 q-cuts, 2500 random positive measures, 15 grid sectors, 3 Perron tests, M16 conditional Schur check, Ward-screening feedback')
print('SCOPE: This is FLOATING POINT regression, not certified continuum/interval calculation.')
