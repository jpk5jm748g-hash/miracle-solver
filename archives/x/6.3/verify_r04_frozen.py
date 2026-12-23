#!/usr/bin/env python3
"""Independent frozen-input evaluation, no numerical proposal generation."""
import json,sys
from fractions import Fraction as F
from pathlib import Path
import helium_r04 as r
import hylleraas_cert as h
r.testmul();r.check_hnum()
for p in ([Path(x) for x in sys.argv[1:]] or sorted(Path('.').glob('he_r04_*.json'))):
    a=json.loads(p.read_text()); M=None if a['mass']=='infinite' else F(a['mass']); beta=F(-17,8) if a['parity'] else F(-67,30)
    assert all(k%2==a['parity'] for i,j,k in a['exponents'])
    e,v,L=r.certify(a['exponents'],a['coefficients'],M,F(a['zeta']),beta)
    assert e==F(a['rayleigh']) and v==F(a['variance_upper']) and F(a['lower'])<=L and F(a['upper'])>=e
    print(p.name,'PASS frozen exact evaluation',flush=True)
