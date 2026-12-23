#!/usr/bin/env python3
"""Replay frozen R06 response coefficients or recompute frozen scalar certificates.
Response replay uses already certified matrix intervals; --matrix recomputes them.
"""
import json,sys
from fractions import Fraction as F
from pathlib import Path
import helium_r04 as r
import hylleraas_cert as h
import response_r06 as v
from observables_r03 import outward

def energy():
    p='he_r04_30_1_finite.json';a=json.loads(Path(p).read_text());e,var,L=r.certify(a['exponents'],a['coefficients'],F(a['mass']),F(a['zeta']),F(a['beta']))
    assert (e,var)==(F(a['rayleigh']),F(a['variance_upper']))
    assert outward(L,e)==[a['lower'],a['upper']]
    print('frozen 2600-term continuum energy certificate PASS',flush=True)

def response():
    data=json.loads(Path('response_r06_matrix.json').read_text());out=json.loads(Path('response_r06_results.json').read_text());obs=json.loads(Path('observables_r05_results.json').read_text())[0];tail=json.loads(Path('vector_tail_r05_results.json').read_text());old={x['k']:x for x in out['points']}
    pts=v.points(data,obs,list(map(F,old)),old);assert pts==out['points'];got=v.integrate(pts,obs,F(data['energy_upper']),tail,tail['bethe_interval']);assert all(got[k]==out[k] for k in got)
    print('frozen R06 response point and integral replay PASS',len(pts),'nodes',flush=True)
    if '--matrix' in sys.argv:
        assert v.build(data['source'],data['degree'])==data
        print('exact matrix regeneration PASS',flush=True)
if __name__=='__main__':
    if 'energy' in sys.argv:energy()
    if 'response' in sys.argv:response()
