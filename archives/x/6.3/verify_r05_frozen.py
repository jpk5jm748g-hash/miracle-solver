#!/usr/bin/env python3
"""Recheck the R05 energy certificates without regenerating trial coefficients."""
import json
from pathlib import Path
from fractions import Fraction as F
import helium_r04 as r
import hylleraas_cert as h
for p in ['he_r04_26_1_finite.json','he_r04_20_0_finite.json']:
 a=json.loads(Path(p).read_text());e,v,L=r.certify(a['exponents'],a['coefficients'],F(a['mass']),F(a['zeta']),F(a['beta']))
 assert e==F(a['rayleigh']) and v==F(a['variance_upper']) and h.floor12(L)==F(a['lower']) and h.ceil12(e)==F(a['upper'])
 print(p,'PASS',a['interval'],flush=True)
