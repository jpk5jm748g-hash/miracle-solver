#!/usr/bin/env python3
"""Recheck immutable 100-digit integer witnesses without numerical refinement."""
from pathlib import Path
from fractions import Fraction
import json
from verify_r19_projections import variance_integer
root=Path(__file__).resolve().parents[1]
rows=json.loads((root/'certificates/r19_refined_candidates.json').read_text())
assert sorted(r['d'] for r in rows)==list(range(7,13))
for r in rows:
    x=list(map(int,r['integer_real'])); y=list(map(int,r['integer_imag'])); assert len(x)==len(y)==r['d']
    v=variance_integer(x,y)
    assert v==Fraction(int(r['exact_variance_numerator']),int(r['exact_variance_denominator']))
    assert 0<v<Fraction(1,10**190)
    print(f"PASS d={r['d']}: exact strictly positive rational variance < 10^-190")
