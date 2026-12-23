#!/usr/bin/env python3
"""Independent output consistency and scoped acceptance checks; no continuum claim."""
from pathlib import Path
import json
from fractions import Fraction as F
from decimal import Decimal
D=Path(__file__).resolve().parents[1]/'data'
def load(x):return json.loads((D/(x+'.json')).read_text())
def ends(x):return [Decimal(y.strip()) for y in x.strip('[]').split(',')]
s=load('v5_spectral')[0];assert ends(s['improved_H2_lower'])[0]>=Decimal('-1.83310');assert ends(s['essential_threshold_lower'])[0]>=Decimal('-.600');assert ends(s['odd_H2_lower'])[0]>=Decimal('-1.55625')
a=load('v5_contracts');assert ends(a['weak_pulse']['all_excitation_upper'])[1]<Decimal('9.610e-8');assert all(-2<ends(x)[0]<ends(x)[1]<2 for x in a['floquet']['trace_enclosures'])
for row in a['majority']: assert F(row['all_failure_exact'])<=F(1,10**6)
r=sum([load(x) for x in ['v5_jacobi','v5_jacobi_refine','v5_jacobi_slow']],[]);assert len(r)==11;assert max(x['norm_error'] for x in r)<1e-8;assert all(x['initial_eig_residual']<1e-9 and x['target_eig_residual']<1e-9 for x in r);assert abs(r[-1]['final_ground_probability']-.99142042)<1e-6
print('PASS: inherited V4 archive verified separately; new electronic enclosure, weak survival, Floquet, rational policies, 11 Jacobi run records and consistency checks. Physical continuum and manufacturing yield remain OPEN.')
