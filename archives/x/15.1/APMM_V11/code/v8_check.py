#!/usr/bin/env python3
"""Consistency and inherited-file integrity checks; not an independent reproduction of simulations."""
import hashlib,json,re
from decimal import Decimal as D
from pathlib import Path
P=Path(__file__).resolve().parents[1]
skip={'APMM_V7.pdf','APMM_V7.tex','STATUS.md','README.md'}
n=0
for line in (P/'data/v7_SHA256SUMS').read_text().splitlines():
    sha,path=line.split(maxsplit=1);path=path.strip().lstrip('*').removeprefix('./')
    if path in skip:continue
    assert hashlib.sha256((P/path).read_bytes()).hexdigest()==sha,path
    n+=1
print('Inherited non-authority manifest entries verified:',n)
s=json.loads((P/'data/v8_spectral.json').read_text());p=json.loads((P/'data/v8_physical.json').read_text());g=json.loads((P/'data/v8_geometry.json').read_text());x=json.loads((P/'data/v8_github_h3_modes.json').read_text())
from fractions import Fraction
for row in s['prolate']:
    assert Fraction(row['radial_upper_exact'])+Fraction(row['angular_upper_exact'])<0
for row in s['pair_bounds']:
    for key in ('even_criterion_upper','odd_criterion_upper'):
        assert D(row[key].strip('[]').split(',')[1])<1
assert D(s['central_odd_gap_lower'].strip('[]').split(',')[0])>D('.036208')
assert len(x['records'])==6 and x['status']=='success'
assert abs(x['records'][-1]['rows'][1]['harmonic_A_s']-172.57204939230917)<1e-10
assert abs(p['harmonic']['lifetime_s']-1/x['records'][-1]['rows'][1]['harmonic_A_s'])<1e-14
assert D(g['coulomb_lattice']['sufficient_pitch_for_1e_6_norm_error_m'].strip('[]').split(',')[1])<D('.000353507')
print('V8 archived certificate/output consistency checks: PASS')
