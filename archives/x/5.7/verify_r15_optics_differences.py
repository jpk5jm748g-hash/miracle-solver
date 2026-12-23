#!/usr/bin/env python3
"""Exact rational differences of locally certified roots for joint geometry boxes."""
from fractions import Fraction as F
from pathlib import Path
import json
O=Path('results'); x=json.loads((O/'r15_optics_geometry.json').read_text()); rows=[]
assert x['summary'][2]['scale']==.02 and x['summary'][2]['passed']==26
for w in [400,800]:
    points=[r for r in x['points'] if r['wavelength_nm']==w]
    b=next(r for r in points if r['delay_ps']==-5.)
    for r in points:
        a=F(r['center'][1])-F(b['center'][1]); rad=F(str(r['tests'][2]['certificate']['radius']))+F(str(b['tests'][2]['certificate']['radius']))
        lo,hi=a-rad,a+rad; sign='positive' if lo>0 else 'negative' if hi<0 else 'undetermined'
        rows.append(dict(wavelength_nm=w,delay_ps=r['delay_ps'],lower=str(lo),upper=str(hi),lower_float=float(lo),upper_float=float(hi),sign=sign))
for r in rows:
    if r['delay_ps']==.2:assert r['sign']=='positive'
    if r['delay_ps'] in [1,100,1000]:assert r['sign']=='negative'
(O/'r15_optics_differences.json').write_text(json.dumps(dict(scope='same stipulated local branch, stress box only; independent endpoint boxes; not measured error bars',baseline_ps=-5,rows=rows),indent=2)+'\n')
print([(r['wavelength_nm'],r['delay_ps'],r['lower_float'],r['upper_float'],r['sign']) for r in rows if r['delay_ps'] in [.2,1,100,1000,3000]])
