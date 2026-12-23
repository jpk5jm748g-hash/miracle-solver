#!/usr/bin/env python3
"""Recheck archived exact rational prolate signs and global bound, without optimizing."""
from v8_spectral import cert
from pathlib import Path
from fractions import Fraction as F
import json
D=Path(__file__).resolve().parents[1]/'data';x=json.loads((D/'v9_global_ion.json').read_text());rows=x['certificates'];b=[];rs=[]
for row in rows:
 d=row['design'];E,cr=cert(d);assert cr==row['certificate'];r=F(d['R']);rs.append(r);b.append(E+1/r)
assert len(rs)==19
bounds=[min(b[j:j+2])*(1+(rs[j+1]-rs[j])**2/(4*rs[j]**2)) for j in range(len(rs)-1)]
assert min(bounds+[F(-2)+1/rs[0],F(rows[-1]['certificate']['energy_exact'])])==F(-2,3)
print('19 archived exact prolate certificates and global -2/3 bound: PASS')
