#!/usr/bin/env python3
"""Checks exact inequality certificates and finite cut-torus vector-FE solves."""
from fractions import Fraction as F
from pathlib import Path
import sys
p=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(p/'src'))
from r12_finite_seam import run,exact_certificate
c=exact_certificate()
assert c['rigid_bulk_trace_Q_squared_upper_over_pi']=='2592'
assert F(c['event_probability_strict_lower'])==F(9999,10000)
assert c['tail_taylor_partial_sum_float']>240000
r=run()
for f in r['fem']:
 assert f['even_lowest_eight'][6]>0
 assert min(e for _,e in f['odd_lowest_vs_ks'])>0
print('R12 EXACT CERTIFICATE + FREE-BOUNDARY FULL-VECTOR FEM PASS')
