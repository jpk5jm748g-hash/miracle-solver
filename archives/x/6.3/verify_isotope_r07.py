#!/usr/bin/env python3
"""Exact re-evaluation of the frozen 1078-term helion coefficients."""
from pathlib import Path
from fractions import Fraction as F
import json
import helium_r04 as r
from observables_r03 import outward
if __name__=='__main__':
 a=json.loads(Path('he_r07_22_triplet_helion.json').read_text())
 e,v,L=r.certify(a['exponents'],a['coefficients'],F(a['mass']),F(a['zeta']),F(a['beta']))
 assert (e,v)==(F(a['rayleigh']),F(a['variance_upper']))
 assert outward(L,e)==[a['lower'],a['upper']]
 print('frozen helion 1078-term exact continuum certificate PASS',flush=True)
