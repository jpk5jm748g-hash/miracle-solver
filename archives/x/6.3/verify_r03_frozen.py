#!/usr/bin/env python3
"""Re-evaluate frozen polynomial continuum certificates; no SVD or target input."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
import helium_r03 as r
import hylleraas_cert as h
paths=[Path(x) for x in sys.argv[1:]] or sorted(Path('.').glob('he_r03_*_residual.json'))
for p in paths:
    a=json.loads(p.read_text()); M=None if a['mass']=='infinite' else F(a['mass']);beta=F(-17,8) if a['parity'] else F(-67,30)
    assert beta==F(a['beta']) and all(k%2==a['parity'] for i,j,k in a['exponents'])
    _,_,_,e,v,L=r.certify(a['exponents'],a['coefficients'],M,F(a['zeta']),beta)
    assert e==F(a['rayleigh']) and v==F(a['variance_upper'])
    assert F(a['lower'])<=L and F(a['upper'])>=e
    print(p.name,'PASS exact continuum enclosure',flush=True)
